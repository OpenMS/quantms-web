"""The source of the Viewer's identifications over retention time component:
the IDFilter idXMLs (target PSMs at the run's PSM FDR) turned into the columns
the library's ``src.viz.identification.identifications_over_rt`` reads
(``file``, ``rt`` in seconds, ``precursor_error_ppm``).

The precursor error is the one of the mass error component
(``qc_plots.precursor_error_ppm``: measured against the identified peptide's
m/z at its charge, with picks of a 13C isotope peak corrected). Streamlit-free,
so tests call it.
"""
from pathlib import Path

import numpy as np
import pandas as pd

from src.common.qc_plots import _is_decoy, precursor_error_ppm
from src.common.results_helpers import extract_filename_from_idxml, load_idxml

PSM_COLUMNS = ["file", "rt", "precursor_error_ppm"]


def read_psms(idxml_path: Path, mzml_names=None) -> pd.DataFrame:
    """The target PSMs (top hit of each spectrum) of one idXML with their
    retention time and precursor error; a PSM without a retention time is left out."""
    _, peptides = load_idxml(idxml_path)
    file = extract_filename_from_idxml(Path(idxml_path), mzml_names)
    rows = []
    for pep in peptides:
        hits = pep.getHits()
        if not hits or _is_decoy(hits[0]) or not pep.hasRT():
            continue
        hit = hits[0]
        charge = hit.getCharge()
        error = np.nan
        if charge and pep.hasMZ():
            error = precursor_error_ppm(pep.getMZ(), hit.getSequence().getMZ(charge), charge)
        rows.append({"file": file, "rt": float(pep.getRT()), "precursor_error_ppm": error})
    return pd.DataFrame(rows, columns=PSM_COLUMNS)
