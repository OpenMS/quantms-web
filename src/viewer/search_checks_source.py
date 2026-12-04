"""The source of the Viewer's search checks: a run's files turned into the
columns the library's ``src.viz.identification.search_checks`` reads.

- ``passing_psms``: the target PSMs (top hit per spectrum) of an IDFilter
  idXML with ``file``, ``rt`` (seconds) and ``isotope_error`` (13C peaks between
  the precursor and the peptide's monoisotopic m/z, up to three);
- ``database_counts``: target and decoy entries of the database the run
  searched (the decoy FASTA the workflow made, else the user's FASTA).

Streamlit-free, so tests call it.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from src.common.disk_cache import per_file
from src.common.qc_plots import C13_C12_DIFF, MAX_ISOTOPE_ERROR, _is_decoy
from src.common.results_helpers import extract_filename_from_idxml, load_idxml

DECOY_PREFIXES = ("DECOY_", "decoy_", "rev_", "REV_", "XXX_", "reversed_")
PASSING_COLUMNS = ["file", "rt", "isotope_error"]


def isotope_error(observed_mz: float, theoretical_mz: float, charge: int) -> int | None:
    """13C peaks between the observed precursor and the monoisotopic m/z; None beyond three."""
    if not charge or theoretical_mz <= 0:
        return None
    peaks = round((observed_mz - theoretical_mz) * charge / C13_C12_DIFF)
    return int(peaks) if abs(peaks) <= MAX_ISOTOPE_ERROR else None


@per_file
def passing_psms(idxml_path: Path, mzml_names=None) -> pd.DataFrame:
    """One row per target PSM of a filtered idXML: file, retention time, isotope error."""
    _, peptides = load_idxml(idxml_path)
    file = extract_filename_from_idxml(Path(idxml_path), mzml_names)
    rows = []
    for pep in peptides:
        hits = pep.getHits()
        if not hits or _is_decoy(hits[0]):
            continue
        hit = hits[0]
        charge = hit.getCharge()
        theoretical = hit.getSequence().getMZ(charge) if charge else 0.0
        rows.append({
            "file": file,
            "rt": pep.getRT(),
            "isotope_error": isotope_error(pep.getMZ(), theoretical, charge),
        })
    return pd.DataFrame(rows, columns=PASSING_COLUMNS)


def searched_database(run_dir: Path, run_params: dict, fasta_path: Path | None) -> Path | None:
    """The FASTA the run searched: the one the workflow wrote into ``results/database``
    (with contaminants and decoys), else the decoys made next to the user's FASTA,
    else the user's FASTA."""
    db_dir = Path(run_dir) / "results" / "database"
    made = [p for p in db_dir.glob("*.fasta") if not p.name.startswith("contaminants")] if db_dir.is_dir() else []
    if made:
        return max(made, key=lambda p: p.stat().st_mtime)
    if fasta_path is None:
        return None
    decoys = Path(fasta_path).with_suffix(".decoy.fasta")
    if run_params.get("generate-decoys", True) and decoys.is_file():
        return decoys
    return Path(fasta_path) if Path(fasta_path).is_file() else None


def database_counts(fasta: Path) -> tuple[int, int]:
    """(targets, decoys) among the entries of a FASTA, decoys by their accession prefix."""
    targets = decoys = 0
    with open(fasta, "r", errors="ignore") as handle:
        for line in handle:
            if line.startswith(">"):
                if line[1:].startswith(DECOY_PREFIXES):
                    decoys += 1
                else:
                    targets += 1
    return targets, decoys
