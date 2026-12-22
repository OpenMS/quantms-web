"""Identification quality: score distribution, identifications by q-value cutoff, precursor mass error and PSMs per file."""

from pathlib import Path
import pandas as pd
import polars as pl
import streamlit as st
from openms_insight import SeriesPlot

from src.viz.identification import identifications_by_qvalue, precursor_mass_error, score_distribution
from src.common.insight_tables import plot_cache
from src.common.qc_plots import (
    fdr_cutoff, mass_error_histogram, psm_qc_table, psm_qvalue_table, psms_per_file, score_histogram,
)
from src.common.results_helpers import get_run_dir, get_run_params, search_results_dir
from src.viewer.scope import heading, needs_results, scoped, shared_state, zoom


# cache_resource, not cache_data: a hit hands back the cached tables without
# unpickling a copy, which for millions of PSMs took seconds on every rerun.
# Callers only read them (they make new frames with assign/filter).
@st.cache_resource(show_spinner="Reading identifications...", max_entries=4)
def _load_qc_table(paths: tuple[str, ...], mtimes: tuple[float, ...], mzml_names: tuple[str, ...]) -> pd.DataFrame:
    # mtimes only key the cache, so a re-run of the workflow invalidates it
    return pd.concat([psm_qc_table(Path(p), list(mzml_names)) for p in paths], ignore_index=True)


def load_qc(ctx):
    """(all PSMs before filtering, PSMs after the FDR filter, PSM FDR as a fraction); None without results."""
    results_dir = get_run_dir(ctx.workspace) / "results"
    workflow_params = get_run_params(ctx.workspace)
    fdr = min(float(workflow_params.get("psm-fdr-percent", 1.0)), 100.0) / 100.0
    mzml_names = tuple(Path(f).name for f in workflow_params.get("mzML-files", []) or [])

    def table(directory: Path) -> pd.DataFrame | None:
        files = sorted(directory.glob("*.idXML"))
        if not files:
            return None
        return _load_qc_table(tuple(str(f) for f in files), tuple(f.stat().st_mtime for f in files), mzml_names)

    # All PSMs before filtering, so decoys and the FDR cutoff are visible
    all_psms = table(results_dir / "percolator_results")
    if all_psms is None:
        all_psms = table(search_results_dir(results_dir))
    filtered = table(results_dir / "psm_filter")
    if all_psms is None and filtered is None:
        return None
    return all_psms, filtered, fdr


@st.cache_resource(show_spinner="Reading q-values...", max_entries=4)
def _load_qvalues(paths: tuple[str, ...], mtimes: tuple[float, ...], mzml_names: tuple[str, ...]) -> pd.DataFrame:
    return pd.concat([psm_qvalue_table(Path(p), list(mzml_names)) for p in paths], ignore_index=True)


def load_qvalues(ctx):
    """(PSMs with q-value and peptide, whether they are all PSMs before the FDR filter, PSM FDR); None without results."""
    results_dir = get_run_dir(ctx.workspace) / "results"
    workflow_params = get_run_params(ctx.workspace)
    fdr = min(float(workflow_params.get("psm-fdr-percent", 1.0)), 100.0) / 100.0
    mzml_names = tuple(Path(f).name for f in workflow_params.get("mzML-files", []) or [])
    # Before the FDR filter where the run kept them, so a looser cutoff shows what it would gain
    for directory, unfiltered in (
        (results_dir / "percolator_results", True),
        (search_results_dir(results_dir), True),
        (results_dir / "psm_filter", False),
    ):
        files = sorted(directory.glob("*.idXML"))
        if files:
            table = _load_qvalues(tuple(str(f) for f in files), tuple(f.stat().st_mtime for f in files), mzml_names)
            if table["q_value"].notna().any():
                return table, unfiltered, fdr
    return None


def _series(name: str, data: pd.DataFrame, settings: dict, detail=None, note=None) -> None:
    """Draw a library series component; the Viewer's heading replaces its title."""
    SeriesPlot(
        **plot_cache(f"quantms_{name}", data), **zoom(SeriesPlot, name),
        **(settings | heading(detail=detail, note=note)), data=pl.from_pandas(data).lazy(),
    )(key=scoped(name), state_manager=shared_state(), height=340)


def scores(ctx) -> None:
    """Target and decoy PSMs per score, before the FDR filter."""
    loaded = load_qc(ctx)
    if loaded is None or loaded[0] is None or loaded[0].empty:
        return needs_results()
    all_psms, _, fdr = loaded
    data, label, _ = score_histogram(all_psms)
    cutoff = fdr_cutoff(all_psms, fdr)
    targets, decoys = int((~all_psms["decoy"]).sum()), int(all_psms["decoy"].sum())
    note = f"This run: {targets:,} target and {decoys:,} decoy PSMs."
    detail = f"{fdr * 100:.3g} % PSM FDR at {label} ≥ {cutoff:.3g}" if cutoff is not None else None
    if not decoys:
        st.warning("No decoy PSMs found, so the score distribution cannot show the incorrect matches.")
    _series(
        "qc_scores", data,
        score_distribution.settings(2 if decoys else 1, x_label=label, y_label="PSMs", fixed_y_range=False),
        detail=detail, note=note,
    )


def qvalue_curve(ctx) -> None:
    """Target PSMs and peptides passing each q-value cutoff, the run's PSM FDR marked."""
    loaded = load_qvalues(ctx)
    if loaded is None:
        return needs_results("No q-values in this run.")
    table, unfiltered, fdr = loaded
    data = identifications_by_qvalue.curve(table, fdr, limit=None if unfiltered else fdr)
    if data.empty:
        return needs_results("No q-values in this run.")
    psms = identifications_by_qvalue.at(data, "psms", fdr * 100)
    peptides = identifications_by_qvalue.at(data, "peptides", fdr * 100)
    detail = f"{psms:,} PSMs" + (f", {peptides:,} peptides" if peptides is not None else "") + f" at {fdr * 100:.3g} %"
    note = "Target PSMs; a peptide counts at the q-value of its best PSM, which is not a peptide-level FDR."
    if not unfiltered:
        note += " Only PSMs that passed the FDR filter were kept, so the curves end at the run's FDR."
    _series("qc_qvalue_curve", data, identifications_by_qvalue.settings(), detail=detail, note=note)


def mass_error(ctx) -> None:
    """Precursor mass error of the target PSMs after the FDR filter."""
    loaded = load_qc(ctx)
    if loaded is None or loaded[1] is None or loaded[1].empty:
        return needs_results()
    _, filtered, fdr = loaded
    data, median = mass_error_histogram(filtered)
    if median is None:
        return needs_results("No precursor errors in this run.")
    _series(
        "qc_mass_error", data, precursor_mass_error.settings(), detail=f"median {median:+.2f} ppm",
        note=f"Target PSMs at {fdr * 100:.3g} % PSM FDR, isotope errors removed.",
    )
