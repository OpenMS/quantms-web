"""The fragment tolerance of a run's search and its fragment ion exports."""
from src.viewer.fragment_tolerance_source import (
    TOLERANCE, UNIT, fragment_files, fragment_tolerance, tolerance_changes,
)

LFQ = "ProSE"
TMT = "ProSE-TMT"


def _params(instance=LFQ, mode="LFQ", **values):
    return {"analysis-mode": mode, instance: dict(values)}


def test_tolerance_in_ppm_and_default():
    assert fragment_tolerance(_params(**{TOLERANCE: 10.0})) == 10.0
    assert fragment_tolerance({"analysis-mode": "LFQ", "_defaults": {"ProSE": {"Search:precursor:mass_tolerance_lower": 5.0}}}) == 20.0
    assert fragment_tolerance(_params(TMT, "TMT", **{TOLERANCE: 15.0, UNIT: "ppm"})) == 15.0


def test_no_tolerance_for_da_or_earlier_runs():
    assert fragment_tolerance(_params(**{TOLERANCE: 0.02, UNIT: "Da"})) is None
    assert fragment_tolerance({"analysis-mode": "LFQ", "CometAdapter": {"fragment_mass_tolerance": 0.02}}) is None
    assert fragment_tolerance(_params(**{TOLERANCE: 0})) is None


def test_changes_go_to_the_instance_that_searched():
    assert tolerance_changes(_params(), 40) == {"ProSE": {TOLERANCE: 40.0, UNIT: "ppm"}}
    assert tolerance_changes(_params(TMT, "TMT"), 8) == {"ProSE-TMT": {TOLERANCE: 8.0, UNIT: "ppm"}}


def test_fragment_files_follow_the_filtered_identifications(tmp_path):
    (tmp_path / "psm_filter").mkdir()
    (tmp_path / "exports").mkdir()
    for name in ("a", "b"):
        (tmp_path / "psm_filter" / f"{name}_filter.idXML").write_text("")
    (tmp_path / "exports" / "a_filter_fragment_ions.tsv").write_text("mass_error_ppm\n1\n")
    (tmp_path / "exports" / "old_filter_fragment_ions.tsv").write_text("mass_error_ppm\n1\n")
    assert fragment_files(tmp_path) == {"a": tmp_path / "exports" / "a_filter_fragment_ions.tsv"}
    assert fragment_files(tmp_path / "missing") == {}
