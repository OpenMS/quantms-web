"""Streamed result tables built on openms-insight.

``st.dataframe`` ships the whole table to the browser, which stalls on
full-scale runs. An openms-insight ``Table`` caches the data on disk once and
sends one page at a time; its download button exports every row and column.
"""
import hashlib
import tempfile
from pathlib import Path

import pandas as pd
import polars as pl
import streamlit as st
from openms_insight import Table

# Rows sampled when fingerprinting a dataframe that has no source files.
_FINGERPRINT_SAMPLE_ROWS = 2000


def _fingerprint_dataframe(df: pd.DataFrame) -> str:
    """Cheap content hash of a dataframe, for tables computed in the session.

    Hashing every cell on every Streamlit rerun would defeat the purpose for
    large tables, so this combines the shape/schema, the column sums and an
    evenly spaced sample of rows (always including the first and last row).
    """
    digest = hashlib.sha256()
    digest.update(repr((df.shape, [str(c) for c in df.columns], [str(t) for t in df.dtypes])).encode())
    digest.update(df.select_dtypes(include="number").sum().to_numpy(dtype="float64").tobytes())
    if len(df):
        step = max(len(df) // _FINGERPRINT_SAMPLE_ROWS, 1)
        rows = df.iloc[::step].astype(str)
        digest.update(pd.util.hash_pandas_object(rows, index=False).values.tobytes())
        digest.update(df.iloc[[-1]].astype(str).to_csv(index=False).encode())
    return digest.hexdigest()


def plot_cache(name: str, df: pd.DataFrame) -> dict:
    """``cache_id``/``cache_path`` for an insight plot of a table computed in the session.

    Keying the cache on the table's content rebuilds it when an upstream step
    changes the data, and reuses it on every other rerun. Rebuilding on each
    rerun (``regenerate_cache=True``) instead hands the browser new data every
    time the component asks for it, and the plot never leaves "Loading...".
    """
    return {
        "cache_id": f"{name}_{_fingerprint_dataframe(df)[:16]}",
        "cache_path": str(_default_cache_dir()),
    }


def _default_cache_dir() -> Path:
    """Cache location for tables that are not tied to a workflow result directory."""
    workspace = st.session_state.get("workspace")
    base = Path(workspace) if workspace else Path(tempfile.gettempdir(), "quantms-web")
    return base / "insight_tables"


def insight_table(
    data,
    name: str,
    cache_dir=None,
    source_files=(),
    extra_key: str = "",
    title: str | None = None,
    page_size: int = 100,
    column_overrides: dict | None = None,
    display: dict | None = None,
    **table_kwargs,
) -> Table:
    """The openms-insight table ``name``, loaded from its cache or built from ``data``, not drawn.

    ``data`` is the table, or a function returning it: with ``source_files``
    the function is called only when no cache of these files (name, size,
    modification time) and ``extra_key`` exists, so a page drawing a table of
    millions of rows does not read it on every rerun. Without
    ``source_files`` (a table computed in the session) the cache is keyed on a
    fingerprint of the table's content. The template's ``src/viz/tables.py``
    builds it.
    """
    from src.viz.tables import cached_table, source_key

    cache_dir = Path(cache_dir) if cache_dir else _default_cache_dir()
    if not source_files:
        if callable(data):
            data = data()
        extra_key = f"{extra_key}|{_fingerprint_dataframe(data)}"
    return cached_table(
        name,
        cache_path=cache_dir,
        source=source_key(source_files, extra_key),
        frame=data if callable(data) else (lambda: data),
        column_overrides=column_overrides,
        # Every column stays; a table narrower than its columns scrolls sideways
        display={"collapse_columns": False, **(display or {})},
        title=title or name,
        page_size=page_size,
        **table_kwargs,
    )


def show_insight_table(
    df,
    name: str,
    cache_dir=None,
    source_files=(),
    extra_key: str = "",
    title: str | None = None,
    height: int = 500,
    page_size: int = 100,
    state_manager=None,
    column_overrides: dict | None = None,
    display: dict | None = None,
    note: str | None = None,
    **table_kwargs,
) -> Table:
    """Render ``df`` as a server-side paginated openms-insight table, and return it.

    The cache is keyed on ``source_files`` (name, size and modification time)
    and ``extra_key``; when either changes (a rerun, new group assignments) a
    new cache replaces the old one, so the page never shows a previous run's
    rows. ``df`` may be a function returning the table: it is then called only
    when the cache is missing (see ``insight_table``).

    Insight components request a rerun the first time they render, so don't
    draw one only inside ``if st.button(...):``; keep the result in session
    state and render it outside the button block.

    Args:
        df: Table to show, or a function returning it.
        name: Stable name for this table; must be unique per page.
        cache_dir: Directory holding openms-insight caches. Defaults to
            ``<workspace>/insight_tables``.
        source_files: Files the table is derived from.
        extra_key: Anything else the table depends on (e.g. parameters).
        title: Title, also used as the CSV download's file name.
        height: Component height in pixels.
        page_size: Rows per page.
        state_manager: Shared ``StateManager`` for tables linked through
            ``filters``/``interactivity``; defaults to openms-insight's own.
        column_overrides: Extra Tabulator column settings per column name,
            e.g. a ``formatter``. openms-insight stores floats as float32, so
            a column of rounded values needs one to display without noise.
        display: Display options that are no part of the cache, such as
            the ``display()`` of a table of the visualization library, which
            already leaves out what the installed openms-insight lacks.
        note: Figures of the shown run, added to the info icon.
        display: Display options that are no part of the cache, such as
            the ``display()`` of a table of the visualization library, which
            already leaves out what the installed openms-insight lacks.
        **table_kwargs: Passed on to ``Table`` (e.g. ``initial_sort``).
    """
    from src.viewer.scope import heading, retitle, scoped

    head = heading(title or name, note=note)
    table = insight_table(
        df, name, cache_dir, source_files, extra_key, title, page_size, column_overrides,
        display=display, **table_kwargs,
    )
    table = retitle(table, head.get("title"))
    table(key=scoped(f"insight_table_{name}"), height=height, state_manager=state_manager, help=head.get("help"))
    return table


def show_series(df: pd.DataFrame, name: str, height: int = 360, state_manager=None, **plot_kwargs):
    """Draw ``df`` as an openms-insight ``SeriesPlot`` (lines, markers, bars or boxes).

    Cached like ``plot_cache``, on the table's content and the plot's settings,
    so a rerun reuses it and a new table or setting builds it again.
    ``plot_kwargs`` go to ``SeriesPlot`` (``x_column``, ``y_column``, ``mode``,
    ``orientation``, ``series_column``, labels, ...).
    """
    from openms_insight import SeriesPlot

    from src.viewer.scope import heading, scoped

    head = heading(plot_kwargs.pop("title", None), detail=plot_kwargs.pop("detail", None), note=plot_kwargs.pop("note", None))
    help_text = head.pop("help", None)
    plot_kwargs.update(head)
    settings = hashlib.sha1(repr(sorted(plot_kwargs.items())).encode()).hexdigest()[:8]
    cache = plot_cache(f"{name}_{settings}", df)
    plot = SeriesPlot(**cache, data=pl.from_pandas(df).lazy(), **plot_kwargs)
    plot(key=scoped(f"series_{name}"), state_manager=state_manager, height=height, help=help_text)
    return plot
