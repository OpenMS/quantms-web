"""Identification quality: score distribution, precursor mass error and PSMs per file."""

from pathlib import Path
import pandas as pd
import polars as pl
import streamlit as st
from openms_insight import SeriesPlot

from src.viz.identification import precursor_mass_error, score_distribution
from src.common.insight_tables import plot_cache
from src.common.qc_plots import (
    fdr_cutoff, mass_error_histogram, psm_qc_table, psms_per_file, score_histogram,
)
from src.common.calibration import STATUS_HELP, calibration_enabled, calibration_table, set_tolerances_line
from src.common.insight_tables import show_insight_table
from src.common.results_helpers import get_run_dir, get_run_params, search_results_dir, search_tolerances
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
    calibrated_windows(ctx)


def calibrated_windows(ctx) -> None:
    """Per file, the mass windows the search used after its calibration pass (only when it was on)."""
    workflow_params = get_run_params(ctx.workspace)
    if not calibration_enabled(workflow_params):
        return
    results_dir = get_run_dir(ctx.workspace) / "results"
    files = sorted((results_dir / "psm_filter").glob("*.idXML")) or sorted(search_results_dir(results_dir).glob("*.idXML"))
    mzml_names = [Path(f).name for f in workflow_params.get("mzML-files", []) or []]
    tolerances = search_tolerances(workflow_params)
    table = calibration_table(files, mzml_names, tolerances)
    if table.empty:
        return
    show_insight_table(
        table,
        name="calibrated_windows",
        cache_dir=results_dir / "insight_cache",
        source_files=files,
        extra_key=repr(sorted(tolerances.items())),
        title="Mass windows after calibration",
        note=(
            "The search first measured each file's mass errors on its most intense spectra and searched "
            "it with windows tightened to them. " + set_tolerances_line(tolerances)
        ),
        height=min(400, 110 + 40 * len(table)),
        layout="fitColumns",
        column_overrides={
            "File": {"widthGrow": 4, "minWidth": 220},
            "Precursor": {"widthGrow": 1, "minWidth": 100, "hozAlign": "right", "headerTooltip": "Precursor window searched"},
            "Fragment": {"widthGrow": 1, "minWidth": 100, "hozAlign": "right", "headerTooltip": "Fragment tolerance searched"},
            "Calibrated": {"widthGrow": 3, "minWidth": 150, "hozAlign": "left", "headerTooltip": STATUS_HELP},
        },
    )
