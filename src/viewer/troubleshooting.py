"""Troubleshooting: the questions users ask when a run identifies less than expected,
with what to do. Shown at the end of Understand your Results; the Identification
diagnostics and the explanation of an empty run link each cause they name to its
entry. Streamlit-free, so the matching of causes to entries can be tested directly.
"""

from __future__ import annotations

PAGE = "understand_results"
ANCHOR = "troubleshooting"

# (id, group, question, answer). The id is the entry's anchor on the page, so links
# to it stay valid: never rename one.
QUESTIONS = [
    # --- Few or no identifications ---
    ("few-identifications", "Few or no identifications",
     "Why did my run identify so few peptides?",
     "Start with the **Identification diagnostics** component in Explore results: it "
     "compares every file's ID rate (identified MS2 spectra / all MS2 spectra) with the "
     "rate a search like yours usually reaches, and names the likely causes per file. The "
     "most common ones, in order: the database does not fit the sample, the mass "
     "tolerances do not fit the instrument, the spectra are profile data, the sample "
     "itself gave little (contaminants), or the run is too small for a strict FDR."),
    ("no-ms2", "Few or no identifications",
     "A file has no MS2 spectra.",
     "Only MS2 (fragmentation) spectra are searched. Check that the file was acquired in "
     "data-dependent mode and was not filtered to MS1 when it was converted to mzML. "
     "**View MS data** shows its spectra by MS level."),
    ("profile-spectra", "Few or no identifications",
     "Most MS2 spectra are profile data.",
     "The search expects centroided (peak-picked) spectra. Convert the raw file again with "
     "peak picking switched on for all MS levels (in msconvert: the peakPicking filter "
     "with MS levels 1-)."),
    ("dia-data", "Few or no identifications",
     "Can I search data-independent (DIA) runs?",
     "No. This app searches data-dependent (DDA) runs, where each MS2 spectrum comes from "
     "one selected precursor. A DIA run gives very few identifications here; analyse it "
     "with a DIA workflow."),
    # --- Settings ---
    ("mass-calibration", "Settings",
     "The median precursor error is far from zero.",
     "The instrument's mass calibration is off, so many correct matches fall outside the "
     "precursor tolerance. Widen the precursor tolerance on the **Database search** tab "
     "(for an Orbitrap 20 to 30 ppm instead of 10) and run again, or recalibrate the "
     "instrument for the next measurements."),
    ("tolerance-too-narrow", "Settings",
     "Many matches lie at the edge of the precursor window.",
     "The precursor tolerance is likely too narrow for the data. Pick the **Instrument** "
     "the files were measured on in *Your analysis* (it sets both tolerances), or widen "
     "the precursor tolerance on the **Database search** tab."),
    ("tolerance-too-wide", "Settings",
     "Does a wider tolerance always find more?",
     "No. A much wider window than the instrument needs lets more wrong candidates "
     "compete with the right one; the FDR then removes more matches and the search "
     "takes longer. Use the tolerances of your instrument, widened only when the "
     "diagnostics show the errors leaving the window."),
    ("ion-trap", "Settings",
     "My fragment spectra come from an ion trap.",
     "Ion-trap fragment spectra are low resolution: their fragment tolerance is about "
     "0.5 Da, not 20 ppm. Pick **Ion trap (CID)** as the Instrument in *Your analysis*; a "
     "high-resolution setting on ion-trap spectra matches almost nothing."),
    ("database-fit", "Settings",
     "How do I know the protein database fits my sample?",
     "Use the proteome of the species the sample comes from, with every protein you "
     "expect (spike-ins and tags too). Describe experiment can download a reference "
     "proteome from UniProt by organism name. A database of the wrong species, or a "
     "small one missing the main proteins, gives few matches and spreads them over many "
     "proteins. A very large database (all of UniProt) makes the FDR stricter and the "
     "search slower."),
    ("enzyme-modifications", "Settings",
     "Which enzyme, missed cleavages and modifications should I set?",
     "They must match the sample preparation: the protease you digested with (usually "
     "Trypsin/P), 2 missed cleavages, carbamidomethylation of C as a fixed modification "
     "if you alkylated, and only the variable modifications you expect (oxidation of M is "
     "common). Every variable modification and missed cleavage multiplies the candidates, "
     "which costs time and identifications. **Open** search in *Your analysis* finds "
     "modifications you did not list."),
    ("contaminants", "Settings",
     "Many matches are on contaminants (keratins, BSA).",
     "The sample itself gave little peptide material, or it was contaminated during "
     "preparation. Keep **Add common contaminants (cRAP)** switched on: contaminant "
     "spectra are then matched to their real proteins instead of to wrong ones of your "
     "database, and are left out of the protein tables."),
    ("labels", "Settings",
     "My TMT or iTRAQ run quantifies nothing.",
     "Pick the label kit (plex) the samples were labelled with in *Your analysis*, and "
     "check that the label is searched as a modification of K and the peptide N-terminus "
     "(**Database search** tab). Reporter ions need fragment spectra that cover their "
     "low m/z range."),
    # --- False discovery rate ---
    ("fdr-levels", "False discovery rate",
     "What do the PSM and protein FDR mean, and which should I use?",
     "The false discovery rate is the share of accepted matches expected to be wrong, "
     "estimated from the matches to decoy proteins. 1 % at both PSM and protein level is "
     "usual for a publication; 5 % keeps more for a first look at a small run. Set the "
     "PSM FDR on the **False discovery rate** tab and the protein FDR on the "
     "**Quantification** tab."),
    ("small-run", "False discovery rate",
     "Why does a small run lose so many matches?",
     "With few target matches the decoy-based estimate is coarse: one decoy match among "
     "fifty is already 2 %. A short test file can therefore lose most of its matches at "
     "1 % FDR. Add files or longer runs, or look at the run at 5 % FDR."),
    ("rescoring", "False discovery rate",
     "What does rescoring do, and what if it did not run?",
     "Rescoring learns from the target and decoy matches of the run which scores tell "
     "them apart, and scores every match again; it typically identifies 20 to 50 % more "
     "peptides at the same FDR. It needs enough matches to learn from, so on a very small "
     "run it may not rescore and the search scores alone set the FDR. Add files or longer "
     "runs so it has enough to learn from; **Run analysis** shows what it reported."),
    ("decoys", "False discovery rate",
     "My FASTA file already has decoy proteins.",
     "That is fine: the app recognises the common decoy prefixes (DECOY_, rev_, XXX_, ...) "
     "and uses them instead of adding its own. A database whose decoys carry another "
     "prefix is searched as if it had none, so its decoys count as targets; rename them, "
     "or use a database without decoys and let the app add them."),
    ("no-proteins", "False discovery rate",
     "Peptides passed, but no protein did.",
     "The protein FDR removed every protein: the matches that passed are spread thinly "
     "over many proteins, as wrong matches are, or there are too few per protein. Check "
     "that the database fits the sample, add spectra, or relax the protein FDR "
     "(proteinFDR on the **Quantification** tab)."),
    # --- Files and runs ---
    ("file-outlier", "Files and runs",
     "One file identifies much less than the others of the run.",
     "Something differs for that file: a failed injection, a shorter gradient, a "
     "different instrument method or a calibration drift. Compare its spectra and "
     "precursor errors with another file in **View MS data** and the QC views, and leave "
     "it out of the comparison if it cannot be explained."),
    ("file-left-out", "Files and runs",
     "A file is missing from the results.",
     "A step failed on that file and the run went on without it; **Run analysis** names "
     "each file left out with the error of the tool. The usual reasons are a broken or "
     "cut-off file and a vendor format that could not be converted."),
    ("slow-run", "Files and runs",
     "The run takes very long.",
     "The search time grows with the number of spectra, the size of the database, every "
     "variable modification and missed cleavage, a nonspecific enzyme and an open "
     "search. Search the species' reference proteome rather than all of UniProt, and keep "
     "the variable modifications to those you expect."),
    ("reproduce", "Files and runs",
     "How do I reproduce a run or share how it was made?",
     "Every run keeps its settings. **Export results** offers each run's processing report "
     "(every tool, version and setting, per input file) and a Methods text for a "
     "publication, and a ZIP of the run that another installation can import. A run's "
     "history offers **Start again with these settings**."),
]

ENTRIES = {qid: {"id": qid, "group": group, "question": question, "answer": answer}
           for qid, group, question, answer in QUESTIONS}
GROUPS = list(dict.fromkeys(group for _, group, _, _ in QUESTIONS))

# Phrases of the cause sentences (src/common/id_diagnosis.py, src/common/empty_result.py)
# and the entry each leads to, checked in order: the first match wins.
CAUSE_KEYWORDS = (
    ("no MS2 spectra", "no-ms2"),
    ("profile data", "profile-spectra"),
    ("calibration", "mass-calibration"),
    ("edge of the", "tolerance-too-narrow"),
    ("contaminants", "contaminants"),
    ("Percolator", "rescoring"),
    ("do not add up to any protein", "no-proteins"),
    ("stricter than any match", "fdr-levels"),
    ("target-decoy estimate", "small-run"),
    ("FDR estimate", "small-run"),
    ("Only ", "no-ms2"),
    ("database does not fit", "database-fit"),
    ("mass tolerance, or the enzyme", "tolerance-too-narrow"),
    ("Matches that are mostly wrong", "database-fit"),
    ("Too few spectra", "small-run"),
    ("Well below the other files", "file-outlier"),
    ("None of the checks", "enzyme-modifications"),
)


def link(qid: str) -> str:
    """The page link of an entry, e.g. /understand_results#small-run."""
    return f"/{PAGE}#{qid}"


def for_cause(text: str) -> str | None:
    """The entry a cause sentence leads to, or None."""
    for phrase, qid in CAUSE_KEYWORDS:
        if phrase in text:
            return qid
    return None


def for_causes(texts) -> list[str]:
    """The entries of several causes (or joined cause texts), each once, in order."""
    found = []
    for text in texts:
        if not isinstance(text, str):
            continue
        # A table cell joins a file's causes with spaces: match every phrase in it
        for phrase, qid in CAUSE_KEYWORDS:
            if phrase in text and qid not in found:
                found.append(qid)
    return found


def what_to_do(text: str) -> str:
    """A cause with a markdown link to its entry, when there is one."""
    qid = for_cause(text)
    return f"{text} [What to do ›]({link(qid)})" if qid else text
