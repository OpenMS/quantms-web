"""The fragment tolerance a run's database search used, the fragment errors
of its identified spectra, and the settings to search again with another
tolerance.

The findings themselves (off-centre, filling the tolerance, wider than needed)
come from the template's ``src/viz/identification/fragment_errors``.
Streamlit-free, so tests call it.
"""
from pathlib import Path

from src.common.results_helpers import _tool_params
from src.viewer.precursor_window_source import search_instance

TOLERANCE = "Search:fragment:mass_tolerance"
UNIT = "Search:fragment:mass_tolerance_unit"
# The fragment ions the Viewer exports for the PSMs that passed the FDR filter
SUFFIX = "_filter_fragment_ions.tsv"


def fragment_tolerance(workflow_params: dict) -> float | None:
    """The ± fragment tolerance (ppm) of the run's ProSE search.

    None for a tolerance in Da and for runs searched before the switch to
    ProSE, whose settings cannot be searched again with.
    """
    prose = _tool_params(workflow_params, search_instance(workflow_params))
    if not prose or str(prose.get(UNIT, "ppm")) != "ppm":
        return None
    try:
        tolerance = float(prose.get(TOLERANCE, 20.0))
    except (TypeError, ValueError):
        return None
    return tolerance if tolerance > 0 else None


def fragment_files(results_dir: Path) -> dict[str, Path]:
    """The fragment ion export of each file of the run, by file name.

    Only files whose filtered identifications are in ``psm_filter``, so a
    file the run left out is not judged by an earlier export.
    """
    results_dir = Path(results_dir)
    files = {}
    for idxml in sorted((results_dir / "psm_filter").glob("*.idXML")):
        tsv = results_dir / "exports" / f"{idxml.stem}_fragment_ions.tsv"
        if tsv.is_file():
            files[idxml.stem.removesuffix("_filter")] = tsv
    return files


def tolerance_changes(workflow_params: dict, tolerance: float) -> dict:
    """The params.json changes that search again with ±``tolerance`` ppm fragments."""
    return {search_instance(workflow_params): {TOLERANCE: float(tolerance), UNIT: "ppm"}}
