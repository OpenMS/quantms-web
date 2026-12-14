"""Search checks as a Viewer component: the library's ``search_checks`` table on
the run's PSMs before and after the FDR filter, its files and the database it
searched."""

from pathlib import Path

import pandas as pd
import polars as pl
import streamlit as st
from openms_insight import Table

from src.viewer import protein_data
from src.viewer.panels.overview import load_overview
from src.viewer.panels.qc import load_qc
from src.viewer.scope import heading, needs_results, scoped, shared_state
from src.viewer.search_checks_source import database_counts, passing_psms, searched_database
from src.viz.identification import search_checks
from src.viz.plumbing import cache_name, component


@st.cache_data(show_spinner="Checking the search...")
def _passing(paths: tuple, names: tuple, mtimes: tuple) -> pd.DataFrame:
    """Target PSMs after the filter with retention time and isotope error
    (``mtimes`` only key the cache)."""
    frames = [passing_psms(Path(p), list(names)) for p in paths]
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()


@st.cache_data(show_spinner=False)
def _database(path: str, mtime: float) -> tuple[int, int]:
    return database_counts(Path(path))


def _height(frame) -> int:
    """About three lines for a finding."""
    return min(640, 170 + sum(40 + 26 * (len(f) // 90) for f in frame["Finding"]))


def render(ctx) -> None:
    src = protein_data.sources(ctx)
    loaded = load_qc(ctx)
    if src is None or loaded is None:
        return needs_results()
    all_psms = loaded[0]
    passing = _passing(
        tuple(str(p) for p in src.idxml_files), tuple(src.mzml_names),
        tuple(p.stat().st_mtime for p in src.idxml_files),
    )
    overview = load_overview(ctx)
    files = None
    if overview is not None and {"File", "MS2 spectra"} <= set(overview[0].columns):
        files = overview[0].rename(columns={"File": "file", "MS2 spectra": "ms2_spectra"})[["file", "ms2_spectra"]]
    targets = decoys = None
    database = searched_database(src.run_dir, src.run_params, src.fasta_path)
    if database is not None:
        targets, decoys = _database(str(database), database.stat().st_mtime)

    frame = search_checks.checks(
        all_psms, passing, files, searched=src.mzml_names, target_proteins=targets, decoy_proteins=decoys,
    )
    note = f"{len(src.mzml_names)} files"
    if database is not None:
        note += f"; searched {database.name}: {targets:,} target and {decoys:,} decoy entries"
    note += "."
    detail = f"{len(frame)} finding{'s' if len(frame) != 1 else ''}" if len(frame) else "nothing off"
    settings = search_checks.settings() | heading(detail=detail, note=note)
    if frame.empty:
        frame = pd.DataFrame([{"RowIndex": 0, "File": search_checks.ALL_FILES, "Check": "All checks passed",
                               "Finding": "No file without results, decoys as expected, no isotope or "
                                          "retention time problem."}])
    data = pl.from_pandas(frame)
    table = component(
        Table, src.cache_dir, cache_name("search_checks", data, repr(sorted(settings.items(), key=repr))),
        lambda: {"data": data.lazy(), **settings},
    )
    # A component loaded from its cache has no info text: give it on every render
    table(key=scoped("search_checks"), state_manager=shared_state(), height=_height(frame),
          help=settings.get("help", ""))
