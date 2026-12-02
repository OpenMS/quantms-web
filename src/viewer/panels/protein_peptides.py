"""Coverage and peptides of the picked protein."""
from src.viewer import protein_data
from src.viewer.scope import needs_results


def render(ctx) -> None:
    src = protein_data.sources(ctx)
    if src is None:
        return needs_results()
    protein_data.protein_peptides(src)
