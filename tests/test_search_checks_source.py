"""The search checks' source: passing PSMs with isotope error, the searched database."""
import pyopenms as poms

from src.viewer.search_checks_source import (
    database_counts, isotope_error, passing_psms, searched_database,
)
from src.viz.identification import search_checks

try:  # pyOpenMS >= 3.5.0
    from pyopenms import PeptideIdentificationList
except ImportError:  # pyOpenMS <= 3.4.x
    PeptideIdentificationList = None

C13 = 1.0033548


def _psm(sequence, charge, peaks=0, rt=1200.0, decoy=False):
    seq = poms.AASequence.fromString(sequence)
    hit = poms.PeptideHit()
    hit.setSequence(seq)
    hit.setCharge(charge)
    hit.setScore(0.01)
    hit.setMetaValue("target_decoy", "decoy" if decoy else "target")
    pep = poms.PeptideIdentification()
    pep.setScoreType("q-value")
    pep.setMZ(seq.getMZ(charge) + peaks * C13 / charge)
    pep.setRT(rt)
    pep.setHits([hit])
    return pep


def _write_idxml(path, peptides):
    prot = poms.ProteinIdentification()
    if PeptideIdentificationList:
        pep_list = PeptideIdentificationList()
        for p in peptides:
            pep_list.push_back(p)
    else:
        pep_list = peptides
    poms.IdXMLFile().store(str(path), [prot], pep_list)


def test_isotope_error():
    assert isotope_error(500.0, 500.0, 2) == 0
    assert isotope_error(500.0 + C13 / 2, 500.0, 2) == 1
    assert isotope_error(500.0 + 5 * C13 / 2, 500.0, 2) is None
    assert isotope_error(500.0, 500.0, 0) is None


def test_passing_psms_reads_targets_with_isotope_error(tmp_path):
    path = tmp_path / "run1_prose_perc_filter.idXML"
    _write_idxml(path, [
        _psm("PEPTIDEK", 2), _psm("PEPTIDER", 3, peaks=1), _psm("KEDITPEP", 2, decoy=True),
    ])
    psms = passing_psms.uncached(path, ["run1.mzML"])
    assert psms["file"].tolist() == ["run1.mzML", "run1.mzML"]
    assert psms["isotope_error"].tolist() == [0, 1]
    assert psms["rt"].tolist() == [1200.0, 1200.0]


def test_isotope_finding_from_the_source(tmp_path):
    path = tmp_path / "run1_filter.idXML"
    _write_idxml(path, [_psm("PEPTIDEK", 2, peaks=1 if i % 2 else 0) for i in range(120)])
    out = search_checks.checks(passing=passing_psms.uncached(path, ["run1.mzML"]), searched=["run1.mzML"])
    assert out["Check"].tolist() == ["Isotope peaks"]


def test_searched_database_and_counts(tmp_path):
    fasta = tmp_path / "input" / "yeast.fasta"
    fasta.parent.mkdir()
    fasta.write_text(">P1\nPEPTIDEK\n>P2\nAAAK\n")
    run = tmp_path / "run"
    (run / "results" / "database").mkdir(parents=True)
    assert searched_database(run, {}, fasta) == fasta
    assert database_counts(fasta) == (2, 0)

    decoys = fasta.with_suffix(".decoy.fasta")
    decoys.write_text(">P1\nPEPTIDEK\n>rev_P1\nKEDITPEP\n")
    assert searched_database(run, {}, fasta) == decoys
    assert searched_database(run, {"generate-decoys": False}, fasta) == fasta

    made = run / "results" / "database" / "yeast.con.decoy.fasta"
    made.write_text(">P1\nA\n>CONTAMINANT_K1\nB\n>DECOY_P1\nA\n>DECOY_CONTAMINANT_K1\nB\n")
    (run / "results" / "database" / "contaminants.fasta").write_text(">CONTAMINANT_K1\nB\n")
    assert searched_database(run, {}, fasta) == made
    assert database_counts(made) == (2, 2)
    assert searched_database(tmp_path / "none", {}, None) is None
