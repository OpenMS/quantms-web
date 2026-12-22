"""results_mass_shifts as a Viewer component."""

import hashlib
import shutil
from pathlib import Path
from typing import Callable
import polars as pl
import streamlit as st
from openms_insight import LinePlot, Table
from src.common.mass_shifts import MATCH_TOLERANCE, MIN_PSMS, mass_shift_summary, psm_mass_shifts
from src.common.results_helpers import get_run_dir, get_run_params, search_tolerances
from src.viewer.scope import heading, needs_results, retitle, scoped, shared_state, zoom
from src.viz.identification import mass_shift_histogram, mass_shift_matches, mass_shift_table

# The summary's columns, named as the library's shift table reads them
SHIFT_COLUMNS = {
    "Observed Δ (Da)": "shift", "PSMs": "psms", "Interpretation": "interpretation", "Unimod Δ (Da)": "unimod",
    "Deviation (mDa)": "deviation", "Residues": "residues", "Other matches": "other",
}


def _remembered(paths: tuple, names: tuple):
    """mass_shift_summary of the filtered PSMs, kept with the run (the workflow computes it at its end)."""
    from src.common.disk_cache import cache_root, file_id, remember

    root = cache_root(Path(paths[0]))
    return remember(
        root, "mass_shifts", ("mass_shifts", 2, tuple(file_id(p, root) for p in paths), names),
        lambda: mass_shift_summary(psm_mass_shifts(list(paths), list(names))),
    )


# cache_resource, not cache_data: a hit hands back the cached tables without
# unpickling a copy. Callers only read them (they make new frames with assign/filter).
@st.cache_resource(show_spinner="Computing mass shifts...", max_entries=2)
def summary(paths: tuple, names: tuple, mtimes: tuple):
    """The detected shifts, the histogram and the number of target PSMs.

    Kept with the run apart from the PSM table: that table holds every PSM
    (millions in a large run) and is only read to build its Insight cache,
    so a Viewer whose caches exist opens without reading it.
    """
    from src.common.disk_cache import cache_root, file_id, remember

    root = cache_root(Path(paths[0]))

    def compute():
        shifts, histogram, psms = _remembered(paths, names)
        return shifts, histogram, len(psms)

    return remember(root, "mass_shift_counts", ("mass_shift_counts", 1, tuple(file_id(p, root) for p in paths), names), compute)


def psm_table(paths: tuple, names: tuple):
    """Every target PSM with its shift, read only to build the PSM table's cache."""
    return _remembered(paths, names)[2]


def cache_ids(idxmls: list, mtimes: tuple, shifts) -> dict:
    """The cache ids of the histogram, the shift table and the PSM table."""
    key = hashlib.sha1(("v2|" + "|".join(f"{p}:{m}" for p, m in zip(idxmls, mtimes)) + shifts.to_csv()).encode()).hexdigest()[
        :10
    ]
    ids = {name: f"mass_shift_{name}_{key}" for name in ("histogram", "shifts", "psms")}
    return ids


def build_caches(cache_dir: Path, idxmls: list, mtimes: tuple, shifts, histogram, psms: Callable) -> dict:
    """The caches of the histogram, the shift table and the PSM table; their ids by name.

    Built once per result, keyed on the idXMLs, their modification times and
    the detected shifts (so a change in how shifts are found rebuilds them).
    The workflow calls it at the end of a run (``src/viewer/precompute.py``),
    so the Viewer opens on them. ``psms()`` returns the PSM table; it is
    called only when the caches are missing.
    """
    ids = cache_ids(idxmls, mtimes, shifts)
    if not all((cache_dir / cache_id).is_dir() for cache_id in ids.values()):
        for stale in cache_dir.glob("mass_shift_*"):
            shutil.rmtree(stale, ignore_errors=True)
        cache_dir.mkdir(parents=True, exist_ok=True)
        LinePlot(
            cache_id=ids["histogram"],
            data=pl.from_pandas(histogram).lazy(),
            cache_path=str(cache_dir),
            **mass_shift_histogram.settings(count=("psms", "PSMs"), title="Precursor mass shifts"),
        )
        Table(
            cache_id=ids["shifts"],
            data=pl.from_pandas(shifts.rename(columns=SHIFT_COLUMNS)).lazy(),
            cache_path=str(cache_dir),
            **mass_shift_table.settings(MATCH_TOLERANCE, count=("psms", "PSMs"), entries=None, title="Shifts"),
        )
        psm_data = pl.from_pandas(psms().reset_index(drop=True)).with_row_index("match_id")
        Table(
            cache_id=ids["psms"],
            data=psm_data.lazy(),
            cache_path=str(cache_dir),
            **mass_shift_matches.settings(noun="PSMs"),
        )
    return ids


def render(ctx) -> None:
    run_dir = get_run_dir(ctx.workspace)
    filter_dir = run_dir / "results" / "psm_filter"
    cache_dir = run_dir / "results" / "insight_cache"
    workflow_params = get_run_params(ctx.workspace)
    idxmls = sorted(filter_dir.glob("*.idXML")) if filter_dir.is_dir() else []
    if not idxmls:
        return needs_results()
    mzml_names = [Path(f).name for f in workflow_params.get("mzML-files", [])]
    mtimes = tuple(p.stat().st_mtime for p in idxmls)

    paths = tuple(str(p) for p in idxmls)
    shifts, histogram, n_psms = summary(paths, tuple(mzml_names), mtimes)
    tolerances = search_tolerances(workflow_params)
    tolerance, units = tolerances["precursor"], tolerances["precursor_unit"]
    if units == "Da" and tolerance and float(tolerance) >= 100:
        search_note = f"Open search: precursor tolerance ±{float(tolerance):g} Da."
    else:
        search_note = (
            "Closed search: only shifts within the precursor tolerance. "
            "A wider precursor tolerance in Configure finds modifications outside it."
        )
    if not n_psms:
        st.info("No target PSMs in the filtered results.")
        return
    modified = shifts[
        ~shifts["Interpretation"].isin(["Unmodified"]) & ~shifts["Interpretation"].str.contains("isotope")
    ]
    ids = build_caches(
        cache_dir, idxmls, mtimes, shifts, histogram, lambda: psm_table(paths, tuple(mzml_names))
    )
    state_manager = shared_state()
    head = heading("Precursor mass shifts", note=search_note)
    retitle(LinePlot(cache_id=ids["histogram"], cache_path=str(cache_dir), **zoom(LinePlot, "mass_shifts")), head.get("title"))(
        key=scoped("mass_shift_histogram"), state_manager=state_manager, height=400, help=head.get("help")
    )
    cols = st.columns(4)
    cols[0].metric("Target PSMs", f"{n_psms:,}")
    cols[1].metric("Shifts", f"{len(shifts):,}", help=f"Recurring shifts with at least {MIN_PSMS} PSMs.")
    cols[2].metric(
        "PSMs with a modification shift",
        f"{int(modified['PSMs'].sum()):,}",
        help="PSMs in shifts other than 0 Da and isotope picks.",
    )
    cols[3].metric(
        "Unexplained shifts",
        f"{int((shifts['Interpretation'] == '').sum()):,}",
        help="Shifts with no Unimod modification within 0.02 Da.",
    )
    retitle(Table(cache_id=ids["shifts"], cache_path=str(cache_dir), collapse_columns=False), "Shifts")(
        key=scoped("mass_shift_table"), state_manager=state_manager, height=mass_shift_table.height(len(shifts))
    )
    retitle(Table(cache_id=ids["psms"], cache_path=str(cache_dir), collapse_columns=False), "PSMs of the selected shift")(
        key=scoped("mass_shift_psm_table"), state_manager=state_manager, height=420
    )
