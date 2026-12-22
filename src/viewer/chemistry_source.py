"""The source of the Viewer's sample chemistry component: the IDFilter idXMLs
(target PSMs at the run's PSM FDR) and the run's FASTA turned into the columns
the library's ``src.viz.identification.sample_chemistry`` reads.

Per file one row per distinct peptide (``file``, unmodified ``sequence``,
``missed_cleavages`` for the enzyme the file was searched with, ``k_labelled``
when the search had an isobaric label on K as a variable modification), and the
sequences of the target proteins its peptides map to. The fixed modification on
C and the label come from each file's search parameters. Streamlit-free, so
tests call it.
"""
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from src.common.protein_table import read_fasta
from src.common.qc_plots import _is_decoy
from src.common.results_helpers import extract_filename_from_idxml, load_idxml
from src.viewer.charge_cleavage_source import _digestion, searched_enzyme

PEPTIDE_COLUMNS = ["file", "sequence", "missed_cleavages", "k_labelled"]
LABEL_PREFIXES = ("tmt", "itraq")


@dataclass
class Chemistry:
    """What the component needs of a run."""

    peptides: pd.DataFrame
    proteins: pd.DataFrame
    enzyme: str = ""
    cysteine_mod: str | None = None
    label: str | None = None
    enzymes: list = field(default_factory=list)


def _modifications(protein_ids) -> tuple[list, list]:
    for prot in protein_ids:
        try:
            params = prot.getSearchParameters()
            return [str(m) for m in params.fixed_modifications], [str(m) for m in params.variable_modifications]
        except (AttributeError, RuntimeError):
            continue
    return [], []


def isobaric_label(variable: list) -> str | None:
    """The isobaric label searched on K as a variable modification ("TMT6plex"), None without one."""
    for mod in variable:
        name, _, site = mod.partition(" (")
        if name.lower().startswith(LABEL_PREFIXES) and site.startswith("K"):
            return name
    return None


def cysteine_modification(fixed: list) -> str | None:
    """The fixed modification on C ("Carbamidomethyl (C)"), None without one."""
    return next((m for m in fixed if m.endswith("(C)")), None)


def _k_labelled(sequence, label: str) -> bool | None:
    """Whether a peptide with a K carries ``label`` on one; None for a peptide without K."""
    found = False
    for i in range(sequence.size()):
        residue = sequence.getResidue(i)
        if residue.getOneLetterCode() != "K":
            continue
        found = True
        if residue.isModified() and residue.getModificationName() == label:
            return True
    return False if found else None


def read_file(idxml_path: Path, mzml_names=None):
    """(peptides, accessions, enzyme, fixed, variable) of one idXML."""
    proteins, peptides = load_idxml(idxml_path)
    enzyme = searched_enzyme(proteins)
    digestion = _digestion(enzyme)
    fixed, variable = _modifications(proteins)
    label = isobaric_label(variable)
    file = extract_filename_from_idxml(Path(idxml_path), mzml_names)
    rows, accessions = {}, set()
    for pep in peptides:
        hits = pep.getHits()
        if not hits or _is_decoy(hits[0]):
            continue
        hit = hits[0]
        sequence = hit.getSequence()
        unmodified = sequence.toUnmodifiedString()
        accessions.update(e.getProteinAccession() for e in hit.getPeptideEvidences())
        labelled = _k_labelled(sequence, label) if label else None
        row = rows.get(unmodified)
        if row is None:
            rows[unmodified] = {
                "file": file, "sequence": unmodified,
                "missed_cleavages": digestion.countInternalCleavageSites(unmodified) if digestion else None,
                "k_labelled": labelled,
            }
        elif labelled:
            # A peptide counts as labelled when any of its PSMs is
            row["k_labelled"] = True
    return pd.DataFrame(list(rows.values()), columns=PEPTIDE_COLUMNS), accessions, enzyme, fixed, variable


def read_run(idxml_paths, fasta_path=None, mzml_names=None) -> Chemistry:
    """The component's input for a run's filtered idXMLs."""
    fasta = read_fasta(fasta_path) if fasta_path else {}
    peptide_frames, protein_rows, enzymes, fixed, variable = [], [], [], [], []
    for path in idxml_paths:
        frame, accessions, enzyme, f, v = read_file(Path(path), mzml_names)
        peptide_frames.append(frame)
        enzymes.append(enzyme)
        fixed += f
        variable += v
        if len(frame):
            file = frame["file"].iloc[0]
            protein_rows += [{"file": file, "sequence": fasta[a][1]} for a in sorted(accessions) if a in fasta]
    peptides = pd.concat(peptide_frames, ignore_index=True) if peptide_frames else pd.DataFrame(columns=PEPTIDE_COLUMNS)
    distinct = sorted(set(enzymes))
    return Chemistry(
        peptides, pd.DataFrame(protein_rows, columns=["file", "sequence"]),
        enzyme=", ".join(distinct), cysteine_mod=cysteine_modification(fixed),
        label=isobaric_label(variable), enzymes=distinct,
    )


def is_tryptic(enzymes: list) -> bool:
    """Whether every file was searched with trypsin, so the tryptic shares apply."""
    return bool(enzymes) and all(e.lower().startswith("trypsin") for e in enzymes)
