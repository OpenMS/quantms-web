"""Mass windows a run's database search used after ProSE's calibration pass.

With "Search:calibration:enabled" on, ProSE first searches the most intense
spectra of each file, measures how far off the precursor and fragment masses
are, and searches the file with windows tightened to what it measured (it keeps
the set tolerances when too few matches are confident). The windows it used are
written into each file's identifications (the ``SearchParameters`` of the
idXML), which this module reads back. Streamlit-free, so tests call it.
"""
import re
from pathlib import Path

import pandas as pd

from src.common.results_helpers import _tool_params, extract_filename_from_idxml

PARAMETER = "Search:calibration:enabled"
STATUS_HELP = (
    "Yes: both windows were tightened. Fragment only: the measured precursor error lay entirely to "
    "one side of zero, so the set precursor window was kept. No: too few confident matches to "
    "measure the errors, so the set tolerances were used."
)
COLUMNS = ["File", "Precursor", "Fragment", "Calibrated"]

_SEARCH_PARAMETERS = re.compile(r"<SearchParameters\b[^>]*>", re.DOTALL)
_ATTRIBUTE = re.compile(r'(\w+)="([^"]*)"')
# The header of an idXML is read up to its first PSM; the search parameters come before it
_HEADER_END = "<PeptideIdentification"
_CHUNK = 64 * 1024
_MAX_HEADER = 4 * 1024 * 1024


def calibration_enabled(workflow_params: dict) -> bool:
    """Whether the run's database search had ProSE's calibration pass switched on."""
    tmt = workflow_params.get("analysis-mode", "LFQ") == "TMT"
    value = _tool_params(workflow_params, "ProSE-TMT" if tmt else "ProSE").get(PARAMETER, False)
    return value is True or str(value).lower() == "true"


def searched_window(idxml_path) -> dict | None:
    """Precursor and fragment tolerance an idXML's search used, from its header.

    Returns ``precursor`` (the wider side of the window), ``precursor_ppm``,
    ``fragment`` and ``fragment_ppm``, or None when the file has no search
    parameters. Only the header is read, not the identifications.
    """
    text = ""
    try:
        with open(idxml_path, encoding="utf-8", errors="ignore") as handle:
            while len(text) < _MAX_HEADER:
                chunk = handle.read(_CHUNK)
                if not chunk:
                    break
                text += chunk
                if _SEARCH_PARAMETERS.search(text) or _HEADER_END in text:
                    break
    except OSError:
        return None
    match = _SEARCH_PARAMETERS.search(text)
    if not match:
        return None
    attributes = dict(_ATTRIBUTE.findall(match.group(0)))
    try:
        return {
            "precursor": float(attributes["precursor_peak_tolerance"]),
            "precursor_ppm": attributes.get("precursor_peak_tolerance_ppm", "false") == "true",
            "fragment": float(attributes["peak_mass_tolerance"]),
            "fragment_ppm": attributes.get("peak_mass_tolerance_ppm", "false") == "true",
        }
    except (KeyError, ValueError):
        return None


def _tolerance(value: float, ppm: bool, window: bool = False) -> str:
    unit = "ppm" if ppm else "Da"
    return f"{'±' if window else ''}{value:.3g} {unit}"


def _differs(a: float, b: float) -> bool:
    return abs(a - b) > 1e-6 * max(1.0, abs(b))


def calibration_table(idxml_files, mzml_names, tolerances: dict) -> pd.DataFrame:
    """One row per file: the windows its search used and whether calibration tightened them.

    ``tolerances`` is the run's set search tolerances (``search_tolerances``).
    A file whose windows equal the set ones kept them: ProSE found too few
    confident matches to calibrate. When only the fragment tolerance changed,
    ProSE discarded the precursor calibration because the measured error lay
    entirely on one side of zero (STATUS_HELP says so on the page).
    """
    set_precursor_ppm = tolerances.get("precursor_unit", "ppm") == "ppm"
    rows = []
    for path in idxml_files:
        window = searched_window(path)
        if window is None:
            continue
        precursor = _differs(window["precursor"], float(tolerances["precursor"])) or (
            window["precursor_ppm"] != set_precursor_ppm
        )
        fragment = _differs(window["fragment"], float(tolerances["fragment"])) or (
            window["fragment_ppm"] != bool(tolerances.get("fragment_ppm", True))
        )
        if precursor and fragment:
            status = "Yes"
        elif fragment:
            status = "Fragment only"
        elif precursor:
            status = "Precursor only"
        else:
            status = "No"
        rows.append({
            "File": extract_filename_from_idxml(Path(path), list(mzml_names)),
            "Precursor": _tolerance(window["precursor"], window["precursor_ppm"], window=True),
            "Fragment": _tolerance(window["fragment"], window["fragment_ppm"]),
            "Calibrated": status,
        })
    return pd.DataFrame(rows, columns=COLUMNS)


def set_tolerances_line(tolerances: dict) -> str:
    """The run's set tolerances in words, for the line above the table."""
    precursor = _tolerance(float(tolerances["precursor"]), tolerances.get("precursor_unit", "ppm") == "ppm", True)
    fragment = _tolerance(float(tolerances["fragment"]), bool(tolerances.get("fragment_ppm", True)))
    return f"Set in Describe experiment: precursor {precursor}, fragment {fragment}."
