"""Identifications and precursor mass error over retention time as a Viewer
component: the library's ``identifications_over_rt`` (two line plots, one line
per file) on the run's filtered PSMs."""

from pathlib import Path

import pandas as pd
import streamlit as st
from openms_insight import SeriesPlot

from src.common.results_helpers import get_run_dir, get_run_params
from src.viewer.rt_identifications_source import read_psms
from src.viewer.scope import heading, needs_results, scoped, shared_state, zoom
from src.viz.identification import identifications_over_rt
from src.viz.plumbing import cache_name


@st.cache_data(show_spinner="Binning identifications over retention time...")
def _summary(paths: tuple, names: tuple, mtimes: tuple):
    """The library summary of the filtered PSMs, cached on the idXMLs'
    modification times (``mtimes`` only key the cache)."""
    psms = pd.concat([read_psms(Path(p), list(names)) for p in paths], ignore_index=True)
    return identifications_over_rt.summary(psms) if len(psms) else None


def _lines(name: str, settings: dict, cache_path: Path, **title) -> None:
    """One of the component's line plots; the first takes the Viewer's heading.
    Cached by what it draws, so a change of the library's settings rebuilds it."""
    frame = settings.pop("data")
    SeriesPlot(
        cache_id=cache_name(f"quantms_{name}", frame, sorted(settings.items(), key=repr)),
        cache_path=str(cache_path), **zoom(SeriesPlot, name),
        **(settings | heading(**title)), data=frame.lazy(),
    )(key=scoped(name), state_manager=shared_state(), height=340)


def render(ctx) -> None:
    run_dir = get_run_dir(ctx.workspace)
    filter_dir = run_dir / "results" / "psm_filter"
    idxmls = sorted(filter_dir.glob("*.idXML")) if filter_dir.is_dir() else []
    if not idxmls:
        return needs_results()
    mzml_names = tuple(Path(f).name for f in get_run_params(ctx.workspace).get("mzML-files", []) or [])
    frame = _summary(tuple(str(p) for p in idxmls), mzml_names, tuple(p.stat().st_mtime for p in idxmls))
    if frame is None or frame.empty:
        return needs_results("No target PSMs with a retention time in the filtered results.")
    cache_dir = run_dir / "results" / "insight_cache"

    note = (
        f"Target PSMs at the PSM FDR in {identifications_over_rt.BINS} stretches of the gradient, "
        "the same for every file."
    )
    _lines("identifications_over_rt", identifications_over_rt.count_settings(frame), cache_dir,
           title="Identifications over retention time", note=note)
    if identifications_over_rt.has_errors(frame):
        _lines("precursor_error_over_rt", identifications_over_rt.error_settings(frame), cache_dir,
               title="Precursor mass error over retention time",
               note=f"Median of the PSMs in a stretch; stretches with fewer than "
                    f"{identifications_over_rt.MIN_PSMS} PSMs are left out.")
    else:
        st.caption("The filtered PSMs carry no precursor m/z, so there is no mass error to draw.")
