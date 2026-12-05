"""The identified proteins, peptides and PSMs of a run, and the components drawing them.

The Identification components (protein table, its peptides, their PSMs and the
annotated spectrum of the picked PSM) read the same tables, built once here and
cached, and share the experiment's Insight state, so a protein picked in the
table narrows the peptides, a peptide the PSMs, and a PSM picks the spectrum.

They read only what they draw: ``sources`` finds the run's files without
reading them, the protein table and the coverage come from a small
``summary``, and the peptide and PSM tables are read from their Insight caches
(the full tables are loaded only when a cache is missing), so a run of
millions of PSMs does not hold them in memory on every rerun.
"""
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd
import streamlit as st

from src.common.contaminants import is_contaminant
from src.common.fractions import fraction_samples
from src.common.insight_tables import insight_table, show_insight_table
from src.common.protein_table import build_tables, collect_psms, coverage_html, coverage_placeholder, read_fasta
from src.common.result_filters import add_protein_flags, file_conditions, max_replicates, protein_numeric_filters
from src.common.results_helpers import get_run_dir, get_run_params
from src.viewer.scope import heading, retitle, scoped, shared_state

from src.viz.identification import protein_peptides as protein_peptides_view
from src.viz.identification import protein_psms as protein_psms_view
from src.viz.identification import protein_table as protein_table_view


@st.cache_data(show_spinner="Reading the identifications...")
def _load_psms(paths: tuple, fasta: str | None, mtimes: tuple, mzml_names: tuple):
    # mtimes only key the cache, so a re-run of the workflow invalidates it
    psms = collect_psms([Path(p) for p in paths], list(mzml_names))
    return psms, (read_fasta(fasta) if fasta else {})


# cache_resource, not cache_data: a hit hands back the cached tables without
# unpickling a copy, which for millions of PSMs took seconds on every rerun.
# Callers only read them (they make new frames with assign/filter).
@st.cache_resource(show_spinner="Building protein tables...", max_entries=2)
def _load_tables(paths: tuple, fasta: str | None, mtimes: tuple, mzml_names: tuple, conditions: tuple, samples: tuple = ()):
    from src.common.disk_cache import cache_root, file_id, remember

    # Kept with the run, so the tables the workflow built at its end (precompute) are read, not built again
    root = cache_root(Path(paths[0]))
    files = tuple(file_id(p, root) for p in paths)
    return remember(
        root, "protein_tables", ("protein_tables", 2, files, fasta and file_id(fasta), mzml_names, conditions, samples),
        lambda: _build_tables(paths, fasta, mtimes, mzml_names, conditions, samples),
    )


def _build_tables(paths: tuple, fasta: str | None, mtimes: tuple, mzml_names: tuple, conditions: tuple, samples: tuple):
    psms, fasta_entries = _load_psms(paths, fasta, mtimes, mzml_names)
    files = sorted(psms["file"].unique())
    proteins, peptides, psms_long, coverage = build_tables(psms, fasta_entries, files, dict(samples) or None)
    if not proteins.empty:
        proteins = add_protein_flags(proteins, psms_long, dict(conditions), dict(samples) or None)
    return proteins, peptides, psms_long, coverage, fasta_entries


@dataclass
class ProteinSources:
    """Where the shown run's identifications are, found without reading them."""

    run_dir: Path
    run_params: dict
    cache_dir: Path
    idxml_files: list
    fasta_path: Path | None
    source_files: list
    mzml_names: list
    conditions: dict
    sample_of: dict = field(default_factory=dict)

    @property
    def fasta_found(self) -> bool:
        return self.fasta_path is not None

    @property
    def filter_dir(self) -> Path:
        return self.run_dir / "results" / "psm_filter"

    @property
    def key(self) -> tuple:
        """The arguments of ``_load_tables`` and ``_load_summary``."""
        return (
            tuple(str(p) for p in self.idxml_files),
            str(self.fasta_path) if self.fasta_path else None,
            tuple(p.stat().st_mtime for p in self.source_files),
            tuple(self.mzml_names),
            tuple(sorted(self.conditions.items())),
            tuple(sorted(self.sample_of.items())),
        )


@dataclass
class ProteinData:
    proteins: pd.DataFrame
    peptides: pd.DataFrame
    psms: pd.DataFrame
    coverage: dict
    fasta_entries: dict
    run_dir: Path
    run_params: dict
    cache_dir: Path
    source_files: list
    mzml_names: list
    conditions: dict
    sample_of: dict = field(default_factory=dict)
    fasta_found: bool = True

    @property
    def filter_dir(self) -> Path:
        return self.run_dir / "results" / "psm_filter"


@dataclass
class ProteinSummary:
    """What the protein table and the coverage need: one row per protein, not per PSM."""

    proteins: pd.DataFrame
    coverage: dict
    sequences: dict


def sources(ctx) -> ProteinSources | None:
    """Where the shown run's identifications are; None without filtered identifications."""
    from src.WorkflowTest import WorkflowTest, demo_group

    run_dir = get_run_dir(ctx.workspace)
    run_params = get_run_params(ctx.workspace)
    filter_dir = run_dir / "results" / "psm_filter"
    idxml_files = sorted(filter_dir.glob("*.idXML")) if filter_dir.exists() else []
    if not idxml_files:
        return None
    fasta_path = None
    if run_params.get("fasta-file"):
        try:
            fasta_path = Path(WorkflowTest().file_manager.get_files([run_params["fasta-file"]])[0])
        except (ValueError, IndexError):
            fasta_path = None
    if not (fasta_path and fasta_path.is_file()):
        fasta_path = None
    mzml_names = [Path(f).name for f in run_params.get("mzML-files", []) or []]
    # A run whose samples were split into fractions counts per sample, not per file
    fractions = fraction_samples(filter_dir.parent, run_params) or {}
    sample_of = {f: info["sample"] for f, info in fractions.items()}
    # Conditions from Describe experiment, for "found in n replicates"
    conditions = file_conditions(
        mzml_names,
        lambda name: (fractions.get(name) or {}).get("condition")
        or run_params.get(f"mzML-group-{name}")
        or demo_group(name),
    )
    return ProteinSources(
        run_dir, run_params, run_dir / "results" / "insight_cache", idxml_files, fasta_path,
        [*idxml_files, *([fasta_path] if fasta_path else [])], mzml_names, conditions, sample_of,
    )


def tables(src: ProteinSources):
    """(proteins, peptides, psms, coverage, fasta_entries) of the run: the full tables."""
    return _load_tables(*src.key)


def _build_summary(key: tuple) -> ProteinSummary:
    proteins, _, _, coverage, fasta_entries = _load_tables(*key)
    return ProteinSummary(
        proteins,
        coverage,
        {acc: fasta_entries[acc][1] for acc in coverage if acc in fasta_entries},
    )


# The protein table and the coverage of each protein, kept apart from the PSMs:
# a page that shows proteins does not read millions of PSMs to do so.
@st.cache_resource(show_spinner="Reading the proteins...", max_entries=4)
def _load_summary(paths: tuple, fasta: str | None, mtimes: tuple, mzml_names: tuple, conditions: tuple, samples: tuple = ()):
    from src.common.disk_cache import cache_root, file_id, remember

    key = (paths, fasta, mtimes, mzml_names, conditions, samples)
    root = cache_root(Path(paths[0]))
    files = tuple(file_id(p, root) for p in paths)
    return remember(
        root, "protein_summary", ("protein_summary", 1, files, fasta and file_id(fasta), mzml_names, conditions, samples),
        lambda: _build_summary(key),
    )


def summary(src: ProteinSources) -> ProteinSummary:
    """The run's proteins, their coverage and sequences, without its peptides and PSMs."""
    return _load_summary(*src.key)


def load(ctx) -> ProteinData | None:
    """The shown run's protein, peptide and PSM tables, None without filtered identifications."""
    src = sources(ctx)
    if src is None:
        return None
    proteins, peptides, psms_long, coverage, fasta_entries = tables(src)
    return ProteinData(
        proteins, peptides, psms_long, coverage, fasta_entries, src.run_dir, src.run_params,
        src.cache_dir, src.source_files, src.mzml_names, src.conditions, src.sample_of, src.fasta_found,
    )


def protein_count(data) -> int:
    """Identified target proteins without the contaminants (of a ``ProteinData`` or ``ProteinSummary``)."""
    if data.proteins.empty:
        return 0
    return int((~data.proteins["contaminant"].astype(bool)).sum())


def _place(view, *args) -> dict:
    """Where a table sits among proteins, peptides and PSMs, from the library.

    Enter (or a double click) goes one table down, Backspace one up, and each
    table says where its picked row is ("3 of 132") and what the tables above
    narrow it to. The library's ``display()`` leaves out what the installed
    openms-insight lacks; a template older than it gives no options at all.
    """
    from openms_insight import Table

    display = getattr(view, "display", None)
    return display(Table, *args) if display else {}


def _protein_table_args(src: ProteinSources, proteins: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """The protein table as drawn: its rows and the arguments of its cache."""
    shown = proteins.assign(not_contaminant=~proteins["contaminant"])
    return shown, dict(
        name="proteins",
        cache_dir=src.cache_dir,
        source_files=src.source_files,
        extra_key=f"menu-v1|{'per-sample' if src.sample_of else ''}|{sorted(src.conditions.items())}",
        **protein_table_view.settings(
            list(shown.columns),
            protein_numeric_filters(
                max_replicates(src.conditions, src.sample_of) if "replicates" in proteins.columns else 0
            ),
        ),
    )


def protein_table(src: ProteinSources) -> None:
    """The identified proteins; picking one narrows the components below it."""
    proteins = summary(src).proteins
    if not src.fasta_found:
        st.warning("The FASTA database of this run was not found, so coverage and descriptions cannot be shown.")
    if proteins.empty:
        st.info("No target proteins were identified.")
        return
    shown, args = _protein_table_args(src, proteins)
    show_insight_table(shown, height=420, state_manager=shared_state(), display=_place(protein_table_view), **args)


def _peptide_table_args(src: ProteinSources) -> dict:
    """The peptide table as drawn, so the workflow can build the same cache."""
    return dict(
        name="protein_peptides",
        cache_dir=src.cache_dir,
        source_files=src.source_files,
        extra_key="per-sample" if src.sample_of else "",
        **protein_peptides_view.settings(),
    )


def protein_peptides(src: ProteinSources) -> None:
    """Coverage and peptides of the picked protein; picking a peptide narrows the PSMs."""
    state_manager = shared_state()
    selected = state_manager.get_selection("protein")
    show_insight_table(
        lambda: tables(src)[1], height=420, state_manager=state_manager,
        display=_place(protein_peptides_view), **_peptide_table_args(src),
    )
    # The coverage below the table, so the table starts level with the protein table.
    # The box is always drawn at one height, so picking a protein moves nothing below it.
    found = summary(src) if selected else None
    if found is not None and selected in found.coverage and selected in found.sequences:
        st.html(coverage_html(found.sequences[selected], found.coverage[selected]))
    else:
        st.html(coverage_placeholder("Pick a protein to see which residues its peptides cover."))


def _psm_table_args(src: ProteinSources) -> dict:
    """The PSM table as drawn, so the spectrum reads the picked PSM from the same cache."""
    return dict(
        name="protein_psms",
        cache_dir=src.cache_dir,
        source_files=src.source_files,
        extra_key="with-psm-id-v3",  # the cache follows the source files; name the newer psm column and layout
        **protein_psms_view.settings(),
    )


def protein_psms(src: ProteinSources) -> None:
    """PSMs of the picked protein and peptide; picking one shows its spectrum."""
    show_insight_table(
        lambda: tables(src)[2], height=860, state_manager=shared_state(),
        display=_place(protein_psms_view), **_psm_table_args(src),
    )


def build_table_caches(src: ProteinSources) -> None:
    """Build the caches of the protein, peptide and PSM tables without drawing them.

    Called at the end of a run (``src/viewer/precompute.py``) with the same
    arguments the Viewer draws them with, so their cache ids match and the
    Viewer loads them instead of writing millions of rows on first open.
    """
    proteins = summary(src).proteins
    if not proteins.empty:
        shown, args = _protein_table_args(src, proteins)
        insight_table(shown, **args)
    insight_table(lambda: tables(src)[1], **_peptide_table_args(src))
    insight_table(lambda: tables(src)[2], **_psm_table_args(src))


def picked_psm(src: ProteinSources, selected_psm) -> dict | None:
    """The row of the PSM ``selected_psm``, read from the PSM table's cache."""
    from src.viz.tables import selected_rows

    if not selected_psm:
        return None

    def fallback():
        psms = tables(src)[2]
        return psms[psms["psm"] == selected_psm]

    table = insight_table(lambda: tables(src)[2], **_psm_table_args(src))
    rows = selected_rows(table, {"psm": selected_psm}, "psm", fallback=fallback)
    if rows is None or rows.height == 0:
        return None
    return rows.row(0, named=True)


def psm_spectrum(src: ProteinSources) -> None:
    """The annotated spectrum of the picked PSM.

    It comes from the viewer cache the workflow built for the PSM's file (as in
    the PSM explorer), pointed at this one PSM.
    """
    from openms_insight import SequenceView, StateManager

    from src.common.spectrum_view import ensure_psm_views, fragment_tolerance, psm_mzml_files, show_spectrum

    selected_psm = shared_state().get_selection("psm")
    psm = picked_psm(src, selected_psm)
    if psm is None:
        st.caption("Pick a PSM to see its annotated spectrum.")
        return
    run, psm_id = str(selected_psm).rsplit(":", 1)
    mzml_names = src.mzml_names
    has_views = psm["file"] in mzml_names and ensure_psm_views(
        src.run_dir / "results", src.filter_dir / f"{run}.idXML", src.run_params
    )
    if not has_views or not (src.cache_dir / f"seqview_{run}").is_dir():
        st.info("No spectrum viewer data for this run. Re-run the analysis to create it.")
        return
    viewer_state = StateManager(scoped("proteins_page_spectrum"))
    viewer_state.set_selection("identification", int(psm_id))
    viewer_state.set_selection("file", mzml_names.index(psm["file"]))
    viewer_state.set_selection("spectrum", int(psm["scan"]))
    head = heading("Spectrum")
    retitle(SequenceView(cache_id=f"seqview_{run}", cache_path=str(src.cache_dir)), head.get("title"))(
        help=head.get("help"),
        key=scoped("proteins_seqview"), state_manager=viewer_state, height=420,
    )
    tolerance, ppm = fragment_tolerance(src.run_params)
    # The input mzML, or the run's own copy of its identified spectra
    mzml_path = psm_mzml_files(src.run_params, src.run_dir / "results")[mzml_names.index(psm["file"])]
    show_spectrum(
        src.cache_dir, run, viewer_state,
        peptide=psm["peptide"], charge=int(psm["charge"]), file_index=mzml_names.index(psm["file"]),
        scan=int(psm["scan"]), seqview_key=scoped("proteins_seqview"), key=scoped("proteins"),
        tolerance=tolerance, ppm=ppm, mzml_path=mzml_path, height=420,
    )


__all__ = [
    "ProteinData", "ProteinSources", "ProteinSummary", "is_contaminant", "load", "picked_psm", "protein_count",
    "protein_peptides", "protein_psms", "protein_table", "psm_spectrum", "sources", "summary", "tables",
]
