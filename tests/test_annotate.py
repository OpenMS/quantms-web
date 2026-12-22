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


def test_precursor_error_compares_mz_at_the_picked_charge():
    # A 1000 Da peptide at m/z 501.007276 is a match at 2+ and far off at 3+.
    mz = (1000.0 + 2 * annotate.PROTON) / 2
    assert annotate.precursor_error(1000.0, mz, 2) == pytest.approx(0.0, abs=1e-6)
    assert abs(annotate.precursor_error(1000.0, mz, 3)) > 1e5
    expected = (1000.0 + 2 * annotate.PROTON) / 2
    assert annotate.precursor_error(1000.0, expected * (1 + 1e-5), 2) == pytest.approx(10.0)
    assert annotate.precursor_error(1000.0, float("nan"), 2) is None
    assert annotate.precursor_error(1000.0, None, 2) is None


def test_a_spectrum_without_a_recorded_charge_matches_at_the_picked_charge():
    """Regression: a precursor recorded with charge 0 was compared as if its
    m/z were a neutral mass (about -499,000 ppm for a correct peptide)."""
    scans = pl.DataFrame({"index": [5], "PrecursorMZ": [501.007276], "PrecursorCharge": [0]})
    charge, highest, note = annotate.default_charge(scans, 5)
    assert (charge, highest, note) == (2, annotate.MAX_CHARGE, None)
    error = annotate.precursor_error(1000.0, scans["PrecursorMZ"][0], charge)
    assert abs(error) < 1


def test_default_charge_takes_the_recorded_charge():
    scans = pl.DataFrame({"index": [0, 1], "PrecursorCharge": [0, 3]})
    assert annotate.default_charge(scans, 1) == (3, annotate.MAX_CHARGE, None)
    assert annotate.default_charge(scans, 0) == (2, annotate.MAX_CHARGE, None)
    assert annotate.default_charge(pl.DataFrame({"index": [0]}), 0) == (2, annotate.MAX_CHARGE, None)


def test_default_charge_above_the_usual_range_raises_the_upper_bound():
    """Regression: a recorded +9 was passed to a widget limited to 1..8, which Streamlit refuses."""
    charge, highest, note = annotate.default_charge(pl.DataFrame({"index": [0], "PrecursorCharge": [9]}), 0)
    assert charge == 9 and highest >= 9 and note is None


def test_default_charge_of_a_negative_mode_spectrum_falls_back_with_a_note():
    charge, highest, note = annotate.default_charge(pl.DataFrame({"index": [0], "PrecursorCharge": [-2]}), 0)
    assert 1 <= charge <= highest and charge == 2
    assert note and "-2" in note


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
