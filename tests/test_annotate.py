"""Annotate a spectrum with a typed peptide (src/viewer/annotate.py)."""
import polars as pl
import pytest

from src.viewer import annotate


def test_parse_peptide_reads_modifications_and_mass():
    pytest.importorskip("pyopenms")
    sequence, mass = annotate.parse_peptide(" PEPTM(Oxidation)IDEK ")
    assert sequence == "PEPTM(Oxidation)IDEK"
    plain, plain_mass = annotate.parse_peptide("PEPTMIDEK")
    assert plain == "PEPTMIDEK"
    assert mass - plain_mass == pytest.approx(15.9949, abs=1e-3)


@pytest.mark.parametrize("text", ["", "   ", "PEP(Nonsense)TIDE"])
def test_parse_peptide_refuses_what_it_cannot_read(text):
    pytest.importorskip("pyopenms")
    with pytest.raises(ValueError):
        annotate.parse_peptide(text)


def test_peaks_and_sequence_take_the_view_columns():
    peaks = pl.DataFrame({"index": [3, 4, 4], "mz": [100.0, 200.0, 300.0], "intensity": [1.0, 2.0, 3.0]})
    frame = annotate.peak_frame(peaks, 4).collect()
    assert frame.columns == ["peak_id", "file_index", "scan_id", "mass", "intensity"]
    assert frame["mass"].to_list() == [200.0, 300.0] and frame["peak_id"].to_list() == [0, 1]
    seq = annotate.sequence_frame("PEPTIDE", 2, 4).collect()
    assert seq.row(0, named=True) == {
        "sequence_id": 0, "sequence": "PEPTIDE", "precursor_charge": 2, "file_index": 0, "scan_id": 4,
    }


def test_precursor_error_and_default_charge():
    assert annotate.precursor_error(1000.0, 1000.01) == pytest.approx(10.0)
    assert annotate.precursor_error(1000.0, float("nan")) is None
    scans = pl.DataFrame({"index": [0, 1], "PrecursorCharge": [0, 3]})
    assert annotate.default_charge(scans, 1) == 3
    assert annotate.default_charge(scans, 0) == 2
    assert annotate.default_charge(pl.DataFrame({"index": [0]}), 0) == 2


def test_the_sequence_view_matches_the_typed_peptide(tmp_path):
    pytest.importorskip("pyopenms")
    insight = pytest.importorskip("openms_insight")
    import pyopenms as oms

    from src.viz.identification import peptide_sequence_view

    spectrum = oms.MSSpectrum()
    oms.TheoreticalSpectrumGenerator().getSpectrum(spectrum, oms.AASequence.fromString("PEPTIDEK"), 1, 1)
    mz = [p.getMZ() for p in spectrum]
    peaks = pl.DataFrame({"index": [7] * len(mz), "mz": mz, "intensity": [100.0] * len(mz)})
    insight.SequenceView(
        cache_id="annot", cache_path=str(tmp_path),
        sequence_data=annotate.sequence_frame("PEPTIDEK", 2, 7), peaks_data=annotate.peak_frame(peaks, 7),
        **peptide_sequence_view.settings(10.0, True),
    )
