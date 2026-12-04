"""statistical as a Viewer component."""

import polars as pl
import streamlit as st
from src.common.common import save_params
from src.common.differential import (
    ALL_GROUPS,
    CHANGE_DEFAULTS,
    CHANGE_KEYS,
    PAIR_SEPARATOR,
    change_cutoffs,
    orient,
    pair_choice,
    pair_metadata,
    tested_groups,
)
from src.common.insight_tables import show_insight_table
from src.common.results_helpers import (
    get_abundance_data,
    get_id_column,
    get_sample_group_map,
    group_metadata,
    sample_columns,
    postprocessing_param,
)
from openms_insight.analysis.statistics import calculate_statistical_tests, adjust_fdr_lazy
from src.viewer.scope import needs_results


def render(ctx) -> None:
    params = ctx.params
    # Load primary database assets
    result = get_abundance_data(ctx.workspace)
    if result is None:
        return needs_results()
    pivot_df, expr_df, group_map = result
    id_col = get_id_column(ctx.workspace, pivot_df)
    sample_group_map = get_sample_group_map(ctx.workspace, pivot_df, group_map)
    # --- STEP 1: Upstream Pipeline Tracker (Fallback Architecture) ---
    if "normalized_df" in st.session_state and st.session_state["normalized_df"] is not None:
        base_df = st.session_state["normalized_df"]
        st.info("Working on the output of step 3 (Normalize).")
    elif "imputed_df" in st.session_state and st.session_state["imputed_df"] is not None:
        base_df = st.session_state["imputed_df"]
        st.warning("Step 3 (Normalize) has not been applied: working on the output of step 2.")
    elif "filtered_df" in st.session_state and st.session_state["filtered_df"] is not None:
        base_df = st.session_state["filtered_df"]
        st.warning("Steps 2 and 3 have not been applied: working on the output of step 1.")
    else:
        base_df = pivot_df
        st.warning("Steps 1 to 3 have not been applied: working on the unprocessed table.")
    # log2FC below is the difference of group means, which is only a log2 fold
    # change when the input is log2-scaled (the Normalization default).
    if st.session_state.get("normalized_df") is None:
        st.warning(
            "⚠️ **Input is not log-transformed**: log2FC is computed as the difference of "
            "group means and is only a log2 fold change on log2-scaled data. Run "
            "**Normalization** (default: log2 + median) before testing."
        )
    elif st.session_state.get("normalized_transform", "log2") != "log2":
        st.warning(
            f"⚠️ Normalization used the **{st.session_state['normalized_transform']}** "
            "transformation, so the log2FC column is not a log2 fold change. Use log2 "
            "for fold changes that match the volcano plot axis."
        )
    # 2. Extract actual active sample columns and detect unique biological groups
    sample_cols = sample_columns(base_df, sample_group_map)
    metadata_pl = group_metadata(sample_group_map, sample_cols)
    unique_groups = sorted(set(metadata_pl["group"].to_list()))
    group_count = len(unique_groups)
    with st.expander(
        f"Input: {base_df.shape[0]:,} proteins in {len(sample_cols)} samples from {group_count} groups ({', '.join(unique_groups)})"
    ):
        show_insight_table(base_df, name="statistical-input")
    # --- SECTION 2: Dynamic Statistical Parameter Configuration ---
    st.subheader("Settings")
    col1, col2 = st.columns(2)
    with col1:
        st.markdown("**1. Statistical test**")

        if group_count < 2:
            st.error("❌ Statistical testing requires at least 2 unique sample groups.")
            return

        # Which groups the test compares. With more than two groups a test of
        # all of them at once (an F-test) says a protein differs somewhere, not
        # where, and has no direction; comparing two groups gives the fold
        # change the volcano plot and the comparison table show.
        pair = tested_groups(unique_groups, params.get("postproc-compare-groups"))
        if group_count > 2:
            pairs = [pair_choice(a, b) for a in unique_groups for b in unique_groups if a != b]
            options = pairs + [ALL_GROUPS]
            current = pair_choice(*pair) if pair else ALL_GROUPS
            choice = st.selectbox(
                "Compare",
                options=options,
                index=options.index(current),
                format_func=lambda o: (
                    "All groups at once (does a protein differ anywhere)" if o == ALL_GROUPS
                    else "{1} vs. {0}".format(*o.split(PAIR_SEPARATOR, 1))
                ),
                help="The fold change is the second group relative to the first: positive means higher in it.",
            )
            if choice != params.get("postproc-compare-groups"):
                params["postproc-compare-groups"] = choice
                # The result shown belongs to the groups compared before
                st.session_state.pop("statistics_df", None)
                st.session_state.pop("comparison_settings", None)
            pair = tested_groups(unique_groups, choice)
        test_groups = 2 if pair else group_count

        # Route available method options dynamically based on the group count
        if test_groups == 2:
            method_options = ["limma_like", "welch", "paired"]
            help_text = "'limma_like' uses Empirical Bayes variance shrinking. 'welch' is for unequal variances. 'paired' is for dependent samples."
        else:
            method_options = ["limma_like", "anova"]
            help_text = (
                "'limma_like' supports multi-group design matrices. 'anova' computes standard row-wise One-way ANOVA."
            )

        selected_method = st.selectbox(
            "Test",
            options=method_options,
            index=method_options.index(postprocessing_param(params, "postproc-stat-test", method_options)),
            key="postproc-stat-test",
            help=help_text,
        )
    with col2:
        st.markdown("**2. Correction for testing many proteins**")
        fdr_options = ["BH", "Bonferroni", "None"]
        selected_fdr = st.selectbox(
            "Correction",
            options=fdr_options,
            index=fdr_options.index(postprocessing_param(params, "postproc-fdr", fdr_options)),
            key="postproc-fdr",
            help="'BH' (Benjamini-Hochberg) controls False Discovery Rate. 'Bonferroni' is strict Family-Wise Error Rate control.",
        )
    st.markdown("**3. What counts as changed**")
    st.caption(
        "Proteins past both cut-offs are coloured in the volcano plot, marked in the comparison table "
        "and counted as up or down. Changing them does not run the test again."
    )
    for key in CHANGE_KEYS:
        params.setdefault(key, CHANGE_DEFAULTS[key])  # workspaces from before the cut-offs were kept
    fc_default, padj_default = change_cutoffs(params)
    col3, col4 = st.columns(2)
    col3.number_input(
        "Minimum change (|log2 fold change|)",
        min_value=0.0,
        max_value=10.0,
        value=fc_default,
        step=0.1,
        format="%.2f",
        key="postproc-change-fc",
        help="1 = at least twice (or half) as abundant.",
    )
    col4.number_input(
        "Maximum adjusted p-value",
        min_value=0.0001,
        max_value=1.0,
        value=padj_default,
        step=0.01,
        format="%.4f",
        key="postproc-change-padj",
        help="0.05 means about 5 % of the proteins called changed are expected to be false positives.",
    )
    save_params(params)
    # --- SECTION 3: Statistical Query Execution ---
    st.markdown("<br>", unsafe_allow_html=True)
    if st.button("Run the test", type="primary"):

        # Convert active pandas dataframe into polars lazyframe graph
        stats_lazy = pl.from_pandas(base_df).lazy()

        try:
            # Execute Chain 1: Calculate core statistics (Adds log2FC, stat, p-value)
            stats_lazy = calculate_statistical_tests(
                quantification_data=stats_lazy, metadata=pair_metadata(metadata_pl, pair), method=selected_method
            )

            # Execute Chain 2: Adjust Multiple Testing (Adds p-adj)
            stats_lazy = adjust_fdr_lazy(quantification_data=stats_lazy, strategy=selected_fdr)

            # Resolve lazy graph optimization tree and bring back to pandas memory
            statistics_df = orient(stats_lazy.collect().to_pandas(), pair)

            # 💾 Save processing checkpoint inside Session State for Downstream (e.g., Volcano plot, Volcano/Heatmap UI)
            st.session_state["statistics_df"] = statistics_df
            st.session_state.pop("comparison_settings", None)

            st.success(f"Successfully calculated **{selected_method}** test with **{selected_fdr}** FDR correction!")

        except ValueError as val_err:
            st.error(f"The test could not run: {val_err}")
        except Exception as e:
            st.error(f"An unexpected pipeline error occurred: {str(e)}")
    # Results are rendered from session state, outside the button block: the Insight
    # table triggers a rerun the first time it is drawn, which would reset the button
    # and wipe anything shown only while it is pressed.
    statistics_df = st.session_state.get("statistics_df")
    if statistics_df is not None:
        # Display the finalized statistics table view
        st.subheader("Result")
        show_insight_table(statistics_df, name="statistical-result")
    # --- SECTION 4: Test diagnostics ---
    if st.session_state.get("statistics_df") is not None:
        with st.expander("📈 Check the test result", expanded=True):
            from src.viewer.comparison_plots import draw_pvalues

            draw_pvalues(st.session_state["statistics_df"], "statistics-pvalue-histogram")
