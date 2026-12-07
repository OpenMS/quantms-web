"""Mass windows after ProSE's calibration pass, read from the idXML header."""
import os
import sys

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(PROJECT_ROOT)

from src.common.calibration import (  # noqa: E402
    calibration_enabled, calibration_table, searched_window, set_tolerances_line,
)

SET = {"precursor": 20.0, "precursor_unit": "ppm", "fragment": 20.0, "fragment_ppm": True}


def idxml(path, precursor, fragment, precursor_ppm="true", fragment_ppm="true"):
    path.write_text(
        '<?xml version="1.0" encoding="UTF-8"?>\n<IdXML version="1.5">\n'
        f'\t<SearchParameters id="SP_0" db="x.fasta" charges="2:4" enzyme="trypsin/p" '
        f'precursor_peak_tolerance="{precursor}" precursor_peak_tolerance_ppm="{precursor_ppm}" '
        f'peak_mass_tolerance="{fragment}" peak_mass_tolerance_ppm="{fragment_ppm}" >\n'
        '\t</SearchParameters>\n\t<IdentificationRun date="2026-12-01T00:00:00" search_engine="ProSE">\n'
        '\t\t<PeptideIdentification score_type="q-value" higher_score_better="false"/>\n'
        '\t</IdentificationRun>\n</IdXML>\n',
        encoding="utf-8",
    )
    return path


def test_calibration_enabled_reads_the_run_settings():
    assert not calibration_enabled({})
    assert calibration_enabled({"ProSE": {"Search:calibration:enabled": "true"}})
    assert calibration_enabled({"ProSE": {"Search:calibration:enabled": True}})
    assert not calibration_enabled({"ProSE": {"Search:calibration:enabled": "false"}})
    # A default set by the workflow counts as well
    assert calibration_enabled({"_defaults": {"ProSE": {"Search:calibration:enabled": "true"}}})
    # The TMT search is its own instance
    tmt = {"analysis-mode": "TMT", "ProSE-TMT": {"Search:calibration:enabled": "true"}}
    assert calibration_enabled(tmt)
    assert not calibration_enabled({"analysis-mode": "TMT", "ProSE": {"Search:calibration:enabled": "true"}})


def test_searched_window(tmp_path):
    window = searched_window(idxml(tmp_path / "a_filter.idXML", 6.5, 0.02, fragment_ppm="false"))
    assert window == {"precursor": 6.5, "precursor_ppm": True, "fragment": 0.02, "fragment_ppm": False}
    (tmp_path / "empty.idXML").write_text("<IdXML></IdXML>", encoding="utf-8")
    assert searched_window(tmp_path / "empty.idXML") is None
    assert searched_window(tmp_path / "missing.idXML") is None


def test_calibration_table(tmp_path):
    files = [
        idxml(tmp_path / "a_filter.idXML", 6.5, 9.25),
        idxml(tmp_path / "b_filter.idXML", 20, 20),
        idxml(tmp_path / "c_filter.idXML", 20, 11),
    ]
    table = calibration_table(files, ["a.mzML", "b.mzML", "c.mzML"], SET)
    assert list(table["File"]) == ["a.mzML", "b.mzML", "c.mzML"]
    assert list(table["Precursor"]) == ["±6.5 ppm", "±20 ppm", "±20 ppm"]
    assert list(table["Fragment"]) == ["9.25 ppm", "20 ppm", "11 ppm"]
    calibrated = list(table["Calibrated"])
    assert calibrated[0] == "Yes"
    assert calibrated[1] == "No"
    assert calibrated[2] == "Fragment only"


def test_calibration_table_skips_files_without_search_parameters(tmp_path):
    (tmp_path / "x.idXML").write_text("<IdXML></IdXML>", encoding="utf-8")
    assert calibration_table([tmp_path / "x.idXML"], ["x.mzML"], SET).empty


def test_set_tolerances_line():
    assert set_tolerances_line(SET) == "Set in Describe experiment: precursor ±20 ppm, fragment 20 ppm."
    da = {"precursor": 0.5, "precursor_unit": "Da", "fragment": 0.02, "fragment_ppm": False}
    assert set_tolerances_line(da) == "Set in Describe experiment: precursor ±0.5 Da, fragment 0.02 Da."
