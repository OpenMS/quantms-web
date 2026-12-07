import pyopenms as poms

from src.viewer.chemistry_source import (cysteine_modification, is_tryptic, isobaric_label,
                                         read_run)

try:  # pyOpenMS >= 3.5.0
    from pyopenms import PeptideIdentificationList
except ImportError:  # pyOpenMS <= 3.4.x
    PeptideIdentificationList = None


def _psm(sequence, accession="P1", decoy=False):
    hit = poms.PeptideHit()
    hit.setSequence(poms.AASequence.fromString(sequence))
    hit.setCharge(2)
    hit.setScore(0.01)
    hit.setMetaValue("target_decoy", "decoy" if decoy else "target")
    evidence = poms.PeptideEvidence()
    evidence.setProteinAccession(accession)
    hit.setPeptideEvidences([evidence])
    pep = poms.PeptideIdentification()
    pep.setScoreType("q-value")
    pep.setMZ(500.0)
    pep.setRT(100.0)
    pep.setHits([hit])
    return pep


def _write_idxml(path, peptides, fixed=(), variable=()):
    prot = poms.ProteinIdentification()
    params = prot.getSearchParameters()
    params.digestion_enzyme = poms.ProteaseDB().getEnzyme("Trypsin")
    params.fixed_modifications = [m.encode() for m in fixed]
    params.variable_modifications = [m.encode() for m in variable]
    prot.setSearchParameters(params)
    hits = []
    for accession in ("P1", "P2", "DECOY_P1"):
        hit = poms.ProteinHit()
        hit.setAccession(accession)
        hits.append(hit)
    prot.setHits(hits)
    if PeptideIdentificationList:
        pep_list = PeptideIdentificationList()
        for p in peptides:
            pep_list.push_back(p)
    else:
        pep_list = peptides
    poms.IdXMLFile().store(str(path), [prot], pep_list)


def test_names_from_search_parameters():
    assert isobaric_label(["Oxidation (M)", "TMT6plex (K)", "TMT6plex (N-term)"]) == "TMT6plex"
    assert isobaric_label(["TMT6plex (N-term)"]) is None
    assert cysteine_modification(["Carbamidomethyl (C)"]) == "Carbamidomethyl (C)"
    assert cysteine_modification([]) is None
    assert is_tryptic(["Trypsin"]) and not is_tryptic(["Lys-C"]) and not is_tryptic([])


def test_read_run_peptides_label_and_proteins(tmp_path):
    fasta = tmp_path / "db.fasta"
    fasta.write_text(">P1\nAAAAAAACKGGGGGGGR\n>P2\nCCCCCCCK\n")
    path = tmp_path / "run1_filter.idXML"
    _write_idxml(path, [
        _psm("PEPTIDEK(TMT6plex)"),
        _psm("PEPTIDEK"),  # the same peptide again: counts once, labelled
        _psm("PEPKTIDEK"),  # one missed cleavage, no label
        _psm("PEPTIDER", accession="P2"),  # no K
        _psm("KEDITPEPK", accession="DECOY_P1", decoy=True),
    ], fixed=["Carbamidomethyl (C)"], variable=["TMT6plex (K)", "TMT6plex (N-term)"])
    chem = read_run([path], fasta, ["run1.mzML"])
    assert chem.enzyme == "Trypsin" and chem.cysteine_mod == "Carbamidomethyl (C)"
    assert chem.label == "TMT6plex"
    peptides = chem.peptides.set_index("sequence")
    assert sorted(peptides.index) == ["PEPKTIDEK", "PEPTIDEK", "PEPTIDER"]
    assert peptides["file"].unique().tolist() == ["run1.mzML"]
    assert peptides.loc["PEPKTIDEK", "missed_cleavages"] == 1
    assert peptides.loc["PEPTIDEK", "k_labelled"] is True
    assert peptides.loc["PEPKTIDEK", "k_labelled"] is False
    assert peptides.loc["PEPTIDER", "k_labelled"] is None
    assert chem.proteins["sequence"].tolist() == ["AAAAAAACKGGGGGGGR", "CCCCCCCK"]
