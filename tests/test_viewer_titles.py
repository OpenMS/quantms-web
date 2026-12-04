"""A component's title stays in place while the component reruns: once drawn
above it, it is drawn before the component on the next run, not only after."""

from contextlib import contextmanager, nullcontext
from pathlib import Path
from unittest.mock import MagicMock

import streamlit as st

from src.viewer import catalog
from src.viewer.scope import COMPONENT_KEY

NAME = "pca"  # a component of the whole experiment, with a label


def _draw(monkeypatch, state, events, takes_title=False):
    def slot():
        s = MagicMock()
        s.container.return_value = nullcontext()
        s.empty.side_effect = lambda: events.append("cleared")
        return s

    def panel(_ctx):
        events.append("panel")
        if takes_title:  # a view drew the title itself (scope.heading)
            state.pop(COMPONENT_KEY, None)

    @contextmanager
    def experiment(*_a, **_k):
        yield

    monkeypatch.setattr(st, "session_state", state)
    monkeypatch.setattr(st, "empty", slot)
    monkeypatch.setattr(catalog, "panel", lambda _m: panel)
    monkeypatch.setattr(catalog, "experiment", experiment)
    monkeypatch.setattr(catalog, "_title", lambda _n: events.append("title"))
    catalog.draw("pca", catalog.ViewerContext(Path("."), "run"), NAME)


def test_title_drawn_before_the_component_once_known(monkeypatch):
    state, events = {}, []
    _draw(monkeypatch, state, events)
    assert events == ["panel", "title"]  # first run: only after it
    events.clear()
    _draw(monkeypatch, state, events)
    assert events == ["title", "panel"]  # then before it, so nothing moves


def test_title_dropped_when_a_view_takes_it(monkeypatch):
    state, events = {}, []
    _draw(monkeypatch, state, events)
    events.clear()
    _draw(monkeypatch, state, events, takes_title=True)
    assert events == ["title", "panel", "cleared"]
    events.clear()
    _draw(monkeypatch, state, events, takes_title=True)
    assert events == ["panel"]
