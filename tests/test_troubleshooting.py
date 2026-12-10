"""The troubleshooting answers and the causes that link to them."""

import re

import pandas as pd

from src.common.id_diagnosis import diagnose_identifications
from src.viewer import teaching, troubleshooting as ts


def test_entries_have_unique_anchor_ids():
    ids = [q[0] for q in ts.QUESTIONS]
    assert len(ids) == len(set(ids))
    for qid in ids:
        assert re.fullmatch(r"[a-z0-9]+(-[a-z0-9]+)*", qid)
        assert ts.link(qid) == f"/understand_results#{qid}"


def test_ids_do_not_clash_with_component_anchors():
    taken = {teaching.anchor(name) for name in teaching.COMPONENTS} | {teaching.anchor(v) for v in teaching.VIEWS}
    assert not taken & set(ts.ENTRIES)
    assert ts.ANCHOR not in taken


def test_every_cause_keyword_leads_to_an_entry():
    for _, qid in ts.CAUSE_KEYWORDS:
        assert qid in ts.ENTRIES


def test_id_diagnosis_causes_map_to_entries():
    per_file = pd.DataFrame([
        {"File": "a.mzML", "ID rate (%)": 0.0, "MS2 spectra": 0},
        {"File": "b.mzML", "ID rate (%)": 3.0, "MS2 spectra": 5000, "Profile MS2 (%)": 90.0},
        {"File": "c.mzML", "ID rate (%)": 4.0, "MS2 spectra": 5000, "Mass error (ppm)": 9.0},
        {"File": "d.mzML", "ID rate (%)": 4.0, "MS2 spectra": 5000, "Contaminant PSMs (%)": 40.0,
         "Percolator": False, "Target PSMs": 50},
        {"File": "e.mzML", "ID rate (%)": 5.0, "MS2 spectra": 5000},
    ])
    params = {"Search": {"precursor:mass_tolerance": 10, "precursor:mass_tolerance_unit": "ppm"}}
    table = diagnose_identifications(per_file, params)
    found = ts.for_causes(table["Likely causes"])
    for qid in ("no-ms2", "profile-spectra", "contaminants"):
        assert qid in found
    for causes in table["Likely causes"]:
        assert ts.for_causes([causes])


def test_empty_run_causes_map_to_entries():
    causes = [
        "The PSM FDR of 1 % is stricter than any match reached (12 target PSMs reached the filter).",
        "Only 300 MS2 spectra: with few matches the target-decoy estimate cannot reach small q-values.",
        "Only 300 MS2 spectra in the input: check that the files hold fragmentation (MS2) data.",
        "The protein database does not fit the sample: wrong species.",
        "The precursor or fragment mass tolerance, or the enzyme, does not fit the data.",
        "Too few spectra to estimate an FDR: very small test files often end here.",
        "The 40 PSMs that passed the PSM FDR do not add up to any protein at a protein FDR of 5 %.",
    ]
    assert [ts.for_cause(c) for c in causes] == [
        "fdr-levels", "small-run", "no-ms2", "database-fit", "tolerance-too-narrow",
        "small-run", "no-proteins",
    ]
    linked = ts.what_to_do(causes[0])
    assert linked.endswith("[What to do ›](/understand_results#fdr-levels)")
    assert ts.what_to_do("Something else.") == "Something else."
