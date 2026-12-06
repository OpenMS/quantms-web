"""Identification quality: score distribution, precursor mass error and PSMs per file."""

from pathlib import Path
import pandas as pd
import polars as pl
import streamlit as st
from openms_insight import SeriesPlot

from src.viz.identification import precursor_mass_error, score_distribution
from src.viz.identification.fragment_errors import tolerance_findings
from src.viz.identification.precursor_mass_error import window_findings
from src.common.insight_tables import plot_cache
from src.common.qc_plots import (
    fdr_cutoff, mass_error_histogram, psm_qc_table, psms_per_file, score_histogram,
)
from src.common.results_helpers import get_run_dir, get_run_params, get_run_id, get_runs, search_results_dir
from src.viewer import fragment_tolerance_source as fragment_source
from src.viewer import precursor_window_source as window_source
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
    window_check(ctx, filtered)
    fragment_check(ctx)


def window_check(ctx, filtered: pd.DataFrame) -> None:
    """Whether the precursor window searched fits the errors, with a start to search again."""
    workflow_params = get_run_params(ctx.workspace)
    window = window_source.precursor_window(workflow_params)
    if window is None:
        return
    errors = filtered.loc[~filtered["decoy"], "precursor_error_ppm"].dropna().tolist()
    findings = window_findings(errors, window["lower"], window["upper"],
                               calibrated=window_source.calibrated(workflow_params))
    for i, finding in enumerate(findings):
        with st.container(border=True):
            st.markdown(f":material/warning: **{finding['check']}.** {finding['finding']}")
            if finding["window"] and st.button(
                finding["label"], icon=":material/replay:", key=scoped(f"qc_window_again_{i}"),
                help="Open Describe experiment with this run's files and settings and this precursor "
                     "window. The new run is kept next to this one.",
            ):
                from src.viewer.history_ui import start_again
                run_id = get_run_id(ctx.workspace)
                if run_id:
                    lower, upper = finding["window"]
                    start_again(get_runs(ctx.workspace), run_id,
                                changes=window_source.window_changes(workflow_params, finding["window"]),
                                note=f"with a precursor window of −{lower:g} / +{upper:g} ppm")


@st.cache_data(show_spinner="Reading fragment errors...", max_entries=8)
def _fragment_errors(paths: tuple[str, ...], mtimes: tuple[float, ...]) -> list[list[float]]:
    # mtimes only key the cache, so a re-run of the workflow invalidates it
    return [pl.read_csv(p, separator="\t", columns=["mass_error_ppm"])["mass_error_ppm"].drop_nulls().to_list()
            for p in paths]


def fragment_check(ctx) -> None:
    """Whether the fragment tolerance searched fits the errors of the matched fragments."""
    workflow_params = get_run_params(ctx.workspace)
    tolerance = fragment_source.fragment_tolerance(workflow_params)
    if tolerance is None:
        return
    files = fragment_source.fragment_files(get_run_dir(ctx.workspace) / "results")
    if not files:
        return
    errors = _fragment_errors(tuple(str(p) for p in files.values()),
                              tuple(p.stat().st_mtime for p in files.values()))
    findings = tolerance_findings(dict(zip(files, errors)), tolerance,
                                  calibrated=window_source.calibrated(workflow_params))
    for i, finding in enumerate(findings):
        with st.container(border=True):
            st.markdown(f":material/warning: **Fragment tolerance: {finding['check'].lower()}.** {finding['finding']}")
            if len(finding["files"]) < len(files):
                st.caption("Files: " + ", ".join(finding["files"]))
            if st.button(
                finding["label"], icon=":material/replay:", key=scoped(f"qc_fragment_again_{i}"),
                help="Open Describe experiment with this run's files and settings and this fragment "
                     "tolerance. The new run is kept next to this one.",
            ):
                from src.viewer.history_ui import start_again
                run_id = get_run_id(ctx.workspace)
                if run_id:
                    start_again(get_runs(ctx.workspace), run_id,
                                changes=fragment_source.tolerance_changes(workflow_params, finding["tolerance"]),
                                note=f"with a fragment tolerance of ±{finding['tolerance']:g} ppm")
