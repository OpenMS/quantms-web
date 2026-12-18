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


def precursor_error(peptide_mass: float, measured_mass: float) -> float | None:
    """ppm between the spectrum's precursor mass and the peptide's mass, None
    when the spectrum has no precursor."""
    if measured_mass is None or measured_mass != measured_mass or not peptide_mass:
        return None
    return (measured_mass - peptide_mass) / peptide_mass * 1e6


def default_charge(scans: pl.DataFrame, scan: int) -> int:
    """The precursor charge recorded with spectrum ``scan``, else 2."""
    if "PrecursorCharge" in scans.columns:
        row = scans.filter(pl.col("index") == int(scan))
        if row.height and row["PrecursorCharge"][0]:
            return int(row["PrecursorCharge"][0])
    return 2
