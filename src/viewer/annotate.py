"""Annotate a spectrum with a peptide the user types: the peptide parsed with
pyOpenMS and the picked spectrum's peaks put into the columns of the
library's peptide sequence view (``src/viz/identification/peptide_sequence_view.py``).

Streamlit-free, so the tests can call it.
"""
from __future__ import annotations

import polars as pl

PROTON = 1.007276


def parse_peptide(text: str) -> tuple[str, float]:
    """The peptide in OpenMS notation (``PEPTM(Oxidation)IDE``) and its neutral
    monoisotopic mass. Raises ``ValueError`` for anything pyOpenMS cannot read."""
    import pyopenms as oms

    text = "".join(str(text or "").split())
    if not text:
        raise ValueError("Type a peptide sequence.")
    try:
        sequence = oms.AASequence.fromString(text)
    except Exception as error:  # pyOpenMS raises its own exception types
        raise ValueError(f"'{text}' is not a peptide sequence pyOpenMS can read.") from error
    if sequence.size() == 0:
        raise ValueError("Type a peptide sequence.")
    return sequence.toString(), float(sequence.getMonoWeight())


def sequence_frame(sequence: str, charge: int, scan: int) -> pl.LazyFrame:
    """The one sequence the view shows, matched against spectrum ``scan``."""
    return pl.LazyFrame({
        "sequence_id": [0], "sequence": [sequence], "precursor_charge": [int(charge)],
        "file_index": [0], "scan_id": [int(scan)],
    })


def peak_frame(peaks: pl.DataFrame, scan: int) -> pl.LazyFrame:
    """The peaks of spectrum ``scan`` (``read_tables``' ``peaks``) in the view's peak columns."""
    return (peaks.lazy().filter(pl.col("index") == int(scan))
            .with_row_index("peak_id")
            .select(pl.col("peak_id").cast(pl.Int64), pl.lit(0, dtype=pl.Int64).alias("file_index"),
                    pl.col("index").cast(pl.Int64).alias("scan_id"),
                    pl.col("mz").alias("mass"), "intensity"))


def precursor_error(peptide_mass: float, precursor_mz: float, charge: int) -> float | None:
    """ppm between the spectrum's recorded precursor m/z and the peptide's m/z
    at ``charge`` (the charge picked in the panel, so a spectrum that records
    no charge is compared at the charge the user chose). None when the
    spectrum has no precursor or the charge is not positive."""
    if precursor_mz is None or precursor_mz != precursor_mz or not peptide_mass:
        return None
    if not charge or int(charge) < 1:
        return None
    expected = (peptide_mass + int(charge) * PROTON) / int(charge)
    return (precursor_mz - expected) / expected * 1e6


MAX_CHARGE = 8


def default_charge(scans: pl.DataFrame, scan: int) -> tuple[int, int, str | None]:
    """The charge the panel starts with for spectrum ``scan``, the highest
    charge it offers, and a note when the recorded charge cannot be used.

    A recorded positive charge is taken as it is, also above ``MAX_CHARGE``
    (the panel then offers up to it). Without a recorded charge, or with a
    negative one (negative mode, which the annotation does not support), the
    panel starts at 2."""
    recorded = 0
    if "PrecursorCharge" in scans.columns:
        row = scans.filter(pl.col("index") == int(scan))
        if row.height and row["PrecursorCharge"][0] is not None:
            recorded = int(row["PrecursorCharge"][0])
    if recorded > 0:
        return recorded, max(MAX_CHARGE, recorded), None
    if recorded < 0:
        return 2, MAX_CHARGE, (
            f"The spectrum records the precursor charge {recorded} (negative mode). "
            "Only positive charges can be annotated, so charge 2 is set."
        )
    return 2, MAX_CHARGE, None
