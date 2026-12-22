"""Sample chemistry as a Viewer component: the library's ``sample_chemistry``
table on the run's filtered peptides and the proteins they map to."""

from pathlib import Path

import polars as pl
import streamlit as st
from openms_insight import Table

from src.viewer import protein_data
from src.viewer.chemistry_source import is_tryptic, read_run
from src.viewer.scope import heading, needs_results, scoped, shared_state
from src.viz.identification import sample_chemistry
from src.viz.plumbing import cache_name, component


@st.cache_data(show_spinner="Checking the sample chemistry...")
def _table(paths: tuple, fasta: str | None, names: tuple, mtimes: tuple):
    """The library table and what its note names, cached on the sources'
    modification times (``mtimes`` only key the cache)."""
    run = read_run([Path(p) for p in paths], Path(fasta) if fasta else None, list(names))
    tryptic = is_tryptic(run.enzymes)
    frame = sample_chemistry.table(
        run.peptides, run.proteins, tryptic=tryptic, cysteine_mod=run.cysteine_mod,
        label=run.label, enzyme=run.enzyme or "trypsin",
    )
    return frame, tryptic, run.enzyme, run.cysteine_mod, run.label


def _height(frame) -> int:
    """About three lines for a row with a note, one for the others."""
    notes = frame["Notes"].fillna("")
    return min(640, 110 + sum(36 + 26 * (len(n) // 70) for n in notes))


def render(ctx) -> None:
    src = protein_data.sources(ctx)
    if src is None:
        return needs_results()
    frame, tryptic, enzyme, cysteine_mod, label = _table(
        tuple(str(p) for p in src.idxml_files), str(src.fasta_path) if src.fasta_path else None,
        tuple(src.mzml_names), tuple(p.stat().st_mtime for p in src.source_files),
    )
    if frame.empty:
        return needs_results("No target PSMs in the filtered results.")
    parts = [f"Distinct target peptides at the PSM FDR; searched with {enzyme or 'no enzyme'}, "
             f"{cysteine_mod or 'no fixed modification on C'}"
             + (f", {label} on K as a variable modification." if label else ".")]
    if not tryptic:
        parts.append("The cysteine and cleavage shares need a tryptic search, so they are left out.")
    elif not src.fasta_found:
        parts.append("The expected cysteine share needs the run's FASTA, which was not found.")
    flagged = int(frame["Notes"].fillna("").str.len().gt(0).sum())
    detail = f"{flagged} of {len(frame)} files with a note" if flagged else f"{len(frame)} files, nothing off"
    settings = sample_chemistry.settings(frame) | heading(detail=detail, note=" ".join(parts))
    data = pl.from_pandas(frame)
    table = component(
        Table, src.cache_dir, cache_name("sample_chemistry", data, repr(sorted(settings.items(), key=repr))),
        lambda: {"data": data.lazy(), **settings},
    )
    table(key=scoped("sample_chemistry"), state_manager=shared_state(), height=_height(frame))
