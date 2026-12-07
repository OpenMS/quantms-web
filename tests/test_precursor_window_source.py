"""The precursor window of a run's search and the changes to search again."""
from src.viewer.precursor_window_source import (
    LOWER, UNIT, UPPER, calibrated, precursor_window, window_changes,
)


def _params(mode="LFQ", **search):
    instance = "ProSE-TMT" if mode == "TMT" else "ProSE"
    return {"analysis-mode": mode,
            "_defaults": {instance: {LOWER: 20.0, UPPER: 20.0, UNIT: "ppm"}},
            instance: search}


def test_defaults_and_user_values():
    assert precursor_window(_params()) == {"lower": 20.0, "upper": 20.0}
    assert precursor_window(_params(**{UPPER: 10})) == {"lower": 20.0, "upper": 10.0}


def test_tmt_reads_its_own_instance():
    assert precursor_window(_params("TMT", **{LOWER: 4.5, UPPER: 4.5})) == {"lower": 4.5, "upper": 4.5}


def test_da_window_and_runs_without_prose_are_left_out():
    assert precursor_window(_params(**{UNIT: "Da"})) is None
    assert precursor_window({"CometAdapter": {"precursor_mass_tolerance": 10}}) is None


def test_calibration_switch():
    assert not calibrated(_params())
    assert calibrated(_params(**{"Search:calibration:enabled": "true"}))
    assert calibrated(_params(**{"Search:calibration:enabled": True}))


def test_changes_set_a_ppm_window_on_the_search_instance():
    assert window_changes(_params("TMT"), (50.0, 50.0)) == {
        "ProSE-TMT": {LOWER: 50.0, UPPER: 50.0, UNIT: "ppm"}}
