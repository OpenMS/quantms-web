import pandas as pd
import pyopenms as poms
import pytest

from src.viewer.rt_identifications_source import read_psms
from src.viz.identification import identifications_over_rt as rt

try:  # pyOpenMS >= 3.5.0
    from pyopenms import PeptideIdentificationList
except ImportError:  # pyOpenMS <= 3.4.x
    PeptideIdentificationList = None


def _psm(sequence, charge, rt_seconds, ppm=0.0, decoy=False):
    hit = poms.PeptideHit()
    seq = poms.AASequence.fromString(sequence)
    hit.setSequence(seq)
    hit.setCharge(charge)
    hit.setScore(0.01)
    hit.setMetaValue("target_decoy", "decoy" if decoy else "target")
    pep = poms.PeptideIdentification()
    pep.setScoreType("q-value")
    mz = seq.getMZ(charge)
    pep.setMZ(mz * (1 + ppm / 1e6))
    pep.setRT(rt_seconds)
    pep.setHits([hit])
    return pep


def _write_idxml(path, peptides):
    if PeptideIdentificationList:
        pep_list = PeptideIdentificationList()
        for p in peptides:
            pep_list.push_back(p)
    else:
        pep_list = peptides
    poms.IdXMLFile().store(str(path), [poms.ProteinIdentification()], pep_list)


def test_read_psms_keeps_targets_with_rt_and_error(tmp_path):
    path = tmp_path / "run1_filter.idXML"
    _write_idxml(path, [
        _psm("PEPTIDEK", 2, 600.0, ppm=3.0),
        _psm("PEPTIDER", 3, 1200.0, ppm=-2.0),
        _psm("KEDITPEP", 2, 900.0, decoy=True),
    ])
    psms = read_psms(path, ["run1.mzML"])
    assert psms["file"].tolist() == ["run1.mzML", "run1.mzML"]
    assert psms["rt"].tolist() == [600.0, 1200.0]
    assert psms["precursor_error_ppm"].tolist() == pytest.approx([3.0, -2.0], abs=0.01)


def test_summary_of_two_files_shares_bins(tmp_path):
    a, b = tmp_path / "a_filter.idXML", tmp_path / "b_filter.idXML"
    _write_idxml(a, [_psm("PEPTIDEK", 2, 60.0 * m, ppm=1.0) for m in range(1, 11)])
    _write_idxml(b, [_psm("PEPTIDER", 2, 60.0 * m, ppm=-1.0) for m in range(5, 11)])
    psms = read_psms(a, ["a.mzML", "b.mzML"])
    psms = pd.concat([psms, read_psms(b, ["a.mzML", "b.mzML"])], ignore_index=True)
    frame = rt.summary(psms, bins=2, min_psms=3)
    assert frame["file"].tolist() == ["a.mzML", "a.mzML", "b.mzML", "b.mzML"]
    assert frame["psms"].tolist() == [5, 5, 1, 5]  # edges 1, 5.5, 10 min
    assert frame["error_ppm"].tolist()[0] == pytest.approx(1.0, abs=0.01)
    assert frame["error_ppm"].isna().tolist()[2]  # one PSM is too few for a median
    assert frame["error_ppm"].tolist()[3] == pytest.approx(-1.0, abs=0.01)


def test_component_is_in_the_catalog_and_quality_control_view():
    from src.viewer.catalog import NEEDS, PRESETS
    assert NEEDS["identifications_over_rt"] == "identification"
    qc = next(p for p in PRESETS if p["name"] == "quality_control")
    assert ["identifications_over_rt"] in qc["layout"]
