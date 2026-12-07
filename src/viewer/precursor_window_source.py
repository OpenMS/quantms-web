"""The precursor window a run's database search used, and the settings to
search again with another one.

The findings themselves (off-centre, cut off at the edge, wider than needed)
come from the template's ``src/viz/identification/precursor_mass_error``.
Streamlit-free, so tests call it.
"""
from src.common.results_helpers import _tool_params

LOWER = "Search:precursor:mass_tolerance_lower"
UPPER = "Search:precursor:mass_tolerance_upper"
UNIT = "Search:precursor:mass_tolerance_unit"
CALIBRATION = "Search:calibration:enabled"


def search_instance(workflow_params: dict) -> str:
    """The ProSE instance that searched the run (label-free or TMT)."""
    return "ProSE-TMT" if workflow_params.get("analysis-mode", "LFQ") == "TMT" else "ProSE"


def precursor_window(workflow_params: dict) -> dict | None:
    """``{"lower", "upper"}`` (ppm) of the run's ProSE search.

    None for a window in Da (the errors are in ppm, so it cannot be compared
    without each match's mass) and for runs searched before the switch to
    ProSE, whose settings cannot be searched again with.
    """
    instance = search_instance(workflow_params)
    prose = _tool_params(workflow_params, instance)
    if not prose:
        return None
    if str(prose.get(UNIT, "ppm")) != "ppm":
        return None
    try:
        lower = float(prose.get(LOWER, 20.0))
        upper = float(prose.get(UPPER, 20.0))
    except (TypeError, ValueError):
        return None
    if lower <= 0 or upper <= 0:
        return None
    return {"lower": lower, "upper": upper}


def calibrated(workflow_params: dict) -> bool:
    """Whether the search tightened its windows itself (ProSE's calibration pass)."""
    value = _tool_params(workflow_params, search_instance(workflow_params)).get(CALIBRATION, False)
    return value is True or str(value).lower() == "true"


def window_changes(workflow_params: dict, window: tuple[float, float]) -> dict:
    """The params.json changes that search again with ``window`` (lower, upper ppm)."""
    lower, upper = window
    return {search_instance(workflow_params): {LOWER: float(lower), UPPER: float(upper), UNIT: "ppm"}}
