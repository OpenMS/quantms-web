"""Target PSMs and peptides by q-value cutoff."""
from src.viewer.panels import qc


def render(ctx) -> None:
    qc.qvalue_curve(ctx)
