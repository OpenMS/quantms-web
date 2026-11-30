"""Group comparison in one go: filtering, imputation, normalization and statistics.

The four Downstream Analysis pages run these steps one at a time so each can be
tuned. Most users only want the answer with sensible settings, so this module
chains the same openms_insight functions with the settings saved in the
workspace (the shipped defaults unless a step page changed them) and continues
from whatever step the user already applied by hand.
"""
import json

import numpy as np
import pandas as pd
import polars as pl
from openms_insight.analysis.filter import (
    filter_low_abundance,
    filter_low_repeatability,
    filter_low_variance,
)
from openms_insight.analysis.imputation import impute_mar, impute_smallest_value
from openms_insight.analysis.normalization import normalize_samples, scale_data, transform_data
from openms_insight.analysis.statistics import adjust_fdr_lazy, calculate_statistical_tests

STAT_COLUMNS = ["log2FC", "p-value", "p-adj", "stat"]

# Session-state keys of the chain, in order (same as results_helpers.POSTPROCESSING_STEPS).
STEPS = ["filtered_df", "imputed_df", "normalized_df", "statistics_df"]

SETTING_KEYS = [
    "postproc-filter-method",
    "postproc-filter-abundance-percentile",
    "postproc-filter-max-missing",
    "postproc-filter-variance-percentile",
    "postproc-impute-class",
    "postproc-impute-mar-strategy",
    "postproc-impute-mnar-scope",
    "postproc-transform",
    "postproc-normalization",
    "postproc-scaling",
    "postproc-stat-test",
    "postproc-fdr",
    "postproc-compare-groups",
]

# postproc-compare-groups: "" compares the first and the last group (sorted by
# name), "reference|compared" two chosen groups, ALL_GROUPS one test over every
# group (an F-test, which says that a protein differs, not between which groups).
ALL_GROUPS = "all"
PAIR_SEPARATOR = "|"


def default_settings(path: str = "default-parameters.json") -> dict:
    """The shipped downstream-analysis defaults."""
    with open(path, "r", encoding="utf-8") as f:
        defaults = json.load(f)
    return {k: defaults.get(k, "") for k in SETTING_KEYS}


def pair_choice(reference: str, compared: str) -> str:
    """The stored value of postproc-compare-groups for two groups."""
    return f"{reference}{PAIR_SEPARATOR}{compared}"


def tested_groups(groups, choice: str | None) -> tuple[str, str] | None:
    """(reference, compared) groups of the test, or None for one test over all groups.

    ``groups`` are the groups that have samples. With two groups they are
    always the pair (sorted by name unless the choice names them the other way
    round). With more, ``choice`` picks two of them; an empty or stale choice
    falls back to the first and the last group by name.
    """
    groups = sorted({str(g) for g in groups})
    if len(groups) < 2:
        return None
    choice = choice or ""
    if choice == ALL_GROUPS and len(groups) > 2:
        return None
    if PAIR_SEPARATOR in choice:
        reference, compared = choice.split(PAIR_SEPARATOR, 1)
        if reference in groups and compared in groups and reference != compared:
            return reference, compared
    return groups[0], groups[-1]


def pair_metadata(metadata: pl.DataFrame, pair: tuple[str, str] | None) -> pl.DataFrame:
    """The samples of the two tested groups (all samples for a test over all groups)."""
    if pair is None:
        return metadata
    return metadata.filter(pl.col("group").is_in(list(pair)))


def orient(statistics: pd.DataFrame, pair: tuple[str, str] | None) -> pd.DataFrame:
    """Make a positive log2FC mean higher in the compared group.

    openms_insight subtracts the mean of the group that sorts first from the
    one that sorts last; when the chosen reference sorts last, flip the sign.
    """
    if pair is None or sorted(pair)[0] == pair[0]:
        return statistics
    statistics = statistics.copy()
    for col in ("log2FC", "stat"):
        if col in statistics.columns:
            statistics[col] = -statistics[col]
    return statistics


def resolve_settings(params: dict, defaults: dict | None = None) -> dict:
    """Saved settings where present, shipped defaults for the rest."""
    defaults = default_settings() if defaults is None else defaults
    return {k: params.get(k, defaults[k]) for k in SETTING_KEYS}


def strip_stat_columns(df: pd.DataFrame) -> pd.DataFrame:
    return df.drop(columns=[c for c in STAT_COLUMNS if c in df.columns], errors="ignore")


def valid_test(test: str, n_groups: int) -> str:
    """The saved test if it fits the number of groups, else limma_like."""
    allowed = ["limma_like", "welch", "paired"] if n_groups == 2 else ["limma_like", "anova"]
    return test if test in allowed else "limma_like"


def describe_settings(settings: dict, pair: tuple[str, str] | None = None, all_groups: bool = False) -> list[str]:
    """One plain-language line per step, for showing what was run."""
    method = settings["postproc-filter-method"]
    if method == "Low Repeatability":
        filt = (
            f"kept proteins measured in at least {100 - float(settings['postproc-filter-max-missing']):g} % "
            "of the samples of at least one group"
        )
    elif method == "Low Abundance":
        filt = f"removed the {float(settings['postproc-filter-abundance-percentile']):g} % least abundant proteins"
    else:
        filt = f"removed the {float(settings['postproc-filter-variance-percentile']):g} % least variable proteins"
    if settings["postproc-impute-class"].startswith("MNAR"):
        imp = (
            "filled missing values with the protein's lowest measured value (assumes they were too faint to detect)"
            if settings["postproc-impute-mnar-scope"] == "row"
            else "filled missing values with the lowest value of the whole dataset"
        )
    else:
        imp = f"filled missing values with the group {settings['postproc-impute-mar-strategy']}"
    norm = f"{settings['postproc-transform']} transform, {settings['postproc-normalization']} normalization"
    if settings["postproc-scaling"] != "None":
        norm += f", {settings['postproc-scaling']} scaling"
    stat = f"{settings['postproc-stat-test']} test, {settings['postproc-fdr']} correction for multiple testing"
    if pair:
        stat = f"{pair[1]} compared with {pair[0]}: " + stat
    elif all_groups:
        stat = "all groups at once (does a protein differ anywhere): " + stat
    return [f"**Filtering:** {filt}", f"**Missing values:** {imp}", f"**Normalization:** {norm}", f"**Statistics:** {stat}"]


def run_differential(
    pivot_df: pd.DataFrame,
    sample_group_map: dict,
    id_col: str,
    settings: dict,
    done: dict | None = None,
) -> dict:
    """Run the steps of the chain that are not in ``done`` and return all outputs.

    ``done`` maps step keys (see ``STEPS``) to tables the user already produced;
    the chain continues from the latest of them. Returns every step's table plus
    ``normalized_transform`` and the test actually used (``stat_test``).
    Raises ValueError when the samples do not form at least two groups.
    """
    done = {k: v for k, v in (done or {}).items() if k in STEPS and v is not None}
    # Samples without a group stay in the tables but take no part in the comparison
    sample_cols = [
        c for c in pivot_df.columns if sample_group_map.get(c, "Unassigned") != "Unassigned"
    ]
    metadata = pl.DataFrame(
        [{"sample_id": s, "group": sample_group_map[s]} for s in sample_cols],
        schema={"sample_id": pl.String, "group": pl.String},
    )
    groups = sorted({sample_group_map[s] for s in sample_cols})
    if len(groups) < 2:
        raise ValueError(
            "Comparing groups needs at least two groups. Assign a group (e.g. control, treated) "
            "to every sample on the Describe experiment page and run the workflow again."
        )

    out = dict(done)
    out.setdefault("normalized_transform", settings["postproc-transform"])

    if "filtered_df" not in out:
        data = pl.from_pandas(strip_stat_columns(pivot_df)).lazy()
        method = settings["postproc-filter-method"]
        if method == "Low Abundance":
            data = filter_low_abundance(
                quantification_data=data, metadata=metadata, group_column="group",
                threshold_percentile=float(settings["postproc-filter-abundance-percentile"]),
            )
        elif method == "Low Variance":
            data = filter_low_variance(
                quantification_data=data, metadata=metadata, group_column="group",
                threshold_percentile=float(settings["postproc-filter-variance-percentile"]),
            )
        else:
            data = filter_low_repeatability(
                quantification_data=data, metadata=metadata, group_column="group",
                max_missing_ratio=float(settings["postproc-filter-max-missing"]) / 100.0,
            )
        out["filtered_df"] = strip_stat_columns(data.collect().to_pandas())
        if out["filtered_df"].empty:
            raise ValueError(
                "No protein passed the filter. Relax it on the Filtering page (e.g. allow more missing values)."
            )

    if "imputed_df" not in out:
        data = pl.from_pandas(out["filtered_df"]).lazy()
        if settings["postproc-impute-class"].startswith("MAR"):
            data = impute_mar(
                quantification_data=data, metadata=metadata, group_column="group",
                strategy=settings["postproc-impute-mar-strategy"],
            )
        else:
            data = impute_smallest_value(
                quantification_data=data, metadata=metadata, scope=settings["postproc-impute-mnar-scope"],
            )
        out["imputed_df"] = strip_stat_columns(data.collect().to_pandas())

    if "normalized_df" not in out:
        normalization = settings["postproc-normalization"]
        if normalization == "reference_feature":
            # Needs a protein the user names on the Normalization page
            normalization = "median"
        data = transform_data(
            quantification_data=pl.from_pandas(out["imputed_df"]).lazy(),
            metadata=metadata, strategy=settings["postproc-transform"],
        )
        data = normalize_samples(
            quantification_data=data, metadata=metadata, strategy=normalization, id_col=id_col,
            reference_feature=None,
        )
        data = scale_data(quantification_data=data, metadata=metadata, strategy=settings["postproc-scaling"])
        out["normalized_df"] = strip_stat_columns(data.collect().to_pandas())
        out["normalized_transform"] = settings["postproc-transform"]

    pair = tested_groups(groups, settings.get("postproc-compare-groups"))
    out["tested_groups"] = pair
    out["stat_test"] = valid_test(settings["postproc-stat-test"], 2 if pair else len(groups))
    if "statistics_df" not in out:
        data = calculate_statistical_tests(
            quantification_data=pl.from_pandas(out["normalized_df"]).lazy(),
            metadata=pair_metadata(metadata, pair), method=out["stat_test"],
        )
        data = adjust_fdr_lazy(quantification_data=data, strategy=settings["postproc-fdr"])
        out["statistics_df"] = orient(data.collect().to_pandas(), pair)
    return out


def lead_accession(protein_group) -> str:
    """The accession a protein group is picked by: its first target member.

    Group names list accessions separated by ";" (``sp|P1|A;sp|P2|B``); the
    Identification tables list single accessions, so a protein picked in the
    comparison selects its lead protein there, and the other way round.
    """
    members = [m.strip() for m in str(protein_group).split(";") if m.strip()]
    for member in members:
        if not member.startswith(("rev_", "DECOY_", "decoy_")):
            return member
    return members[0] if members else str(protein_group)


# What counts as a changed protein: shown by the volcano plot, the comparison
# table and the summary tiles. Not settings of the test, so changing them
# never computes the comparison again.
CHANGE_KEYS = ("postproc-change-fc", "postproc-change-padj")
CHANGE_DEFAULTS = {"postproc-change-fc": 1.0, "postproc-change-padj": 0.05}


def change_cutoffs(params: dict) -> tuple[float, float]:
    """(minimum |log2 fold change|, maximum adjusted p-value) a changed protein reaches."""
    fc = params.get("postproc-change-fc", CHANGE_DEFAULTS["postproc-change-fc"])
    padj = params.get("postproc-change-padj", CHANGE_DEFAULTS["postproc-change-padj"])
    try:
        return float(fc), float(padj)
    except (TypeError, ValueError):
        return CHANGE_DEFAULTS["postproc-change-fc"], CHANGE_DEFAULTS["postproc-change-padj"]


def raw_p_cutoff(statistics_df: pd.DataFrame, padj: float = 0.05) -> float:
    """The p-value at which the adjusted p-value crosses ``padj``.

    Benjamini-Hochberg keeps the order of the p-values, so a protein has an
    adjusted p-value <= ``padj`` exactly when its p-value is <= the largest
    p-value among those that do. A volcano plot can then show the raw p-value
    on its y-axis, as is usual, and still call the same proteins significant.
    With no protein passing, the cut-off is the smallest one BH could accept
    (``padj`` / number of tests).

    OpenMS-Insight's VolcanoPlot counts a protein as significant when its
    p-value is strictly below the threshold, so the returned value lies just
    above the largest passing p-value.
    """
    df = statistics_df.dropna(subset=["p-value", "p-adj"])
    passing = df.loc[df["p-adj"] <= padj, "p-value"]
    if len(passing):
        return float(np.nextafter(passing.max(), 1.0))
    return padj / max(len(df), 1)


def count_significant(statistics_df: pd.DataFrame, fc: float = 1.0, padj: float = 0.05) -> tuple[int, int]:
    """Proteins up and down at |log2FC| >= fc and adjusted p <= padj."""
    df = statistics_df.dropna(subset=["log2FC", "p-adj"])
    sig = df["p-adj"] <= padj
    return int((sig & (df["log2FC"] >= fc)).sum()), int((sig & (df["log2FC"] <= -fc)).sum())


def comparison_groups(sample_group_map: dict, sample_cols: list, choice: str | None = None) -> tuple[str, str] | None:
    """(reference, compared) groups behind the sign of log2FC.

    A positive log2FC means higher in the compared group. ``choice`` is the
    stored postproc-compare-groups; None when the groups are tested all at once
    (or there are fewer than two). Samples without a group are not compared.
    """
    groups = {
        sample_group_map[s] for s in sample_cols
        if sample_group_map.get(s, "Unassigned") != "Unassigned"
    }
    return tested_groups(groups, choice)
