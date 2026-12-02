"""Online, the captcha guards the workflow pages only: pages that explain the
app (Quick Start, Documentation) open without it."""
import json
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from _example_app import needs_example, needs_pages


def _online(page, monkeypatch, tmp_path):
    monkeypatch.setenv("WORKSPACES_DIR", str(tmp_path))
    app = AppTest.from_file(page)
    settings = json.loads(Path("settings.json").read_text())
    settings["online_deployment"] = True
    settings.setdefault("workspace_sync", {})["enabled"] = False  # page has no navigation
    for tracker in settings["analytics"].values():
        tracker["enabled"] = False
    app.session_state.settings = settings
    return app


@needs_pages("content/documentation.py")
@pytest.mark.parametrize("page", ["content/documentation.py"])
def test_explaining_pages_open_without_captcha(page, monkeypatch, tmp_path):
    app = _online(page, monkeypatch, tmp_path)
    app.run(timeout=30)
    assert not app.exception
    assert app.title and app.title[0].value == "Documentation"
    assert "controllo" not in app.session_state  # never asked


def test_quickstart_and_documentation_skip_captcha():
    for page in ("content/quickstart.py", "content/documentation.py"):
        if not Path(page).exists():
            continue  # an app that replaced the page
        assert "captcha=False" in Path(page).read_text(), page


@needs_example("content/topp_workflow_parameter.py")
def test_workflow_page_still_asks(monkeypatch, tmp_path):
    monkeypatch.delenv("CAPTCHA_ENABLED", raising=False)
    app = _online("content/topp_workflow_parameter.py", monkeypatch, tmp_path)
    app.run(timeout=30)
    assert not app.exception
    # the captcha was asked and is not solved yet
    assert app.session_state["controllo"] is False


def test_captcha_setting_and_environment():
    from src.common.captcha_ import captcha_enabled

    assert captcha_enabled({}, environ={})
    assert not captcha_enabled({"captcha": {"enabled": False}}, environ={})
    # the environment variable decides per deployment
    for off in ("false", "0", "no", "OFF"):
        assert not captcha_enabled({}, environ={"CAPTCHA_ENABLED": off})
    assert captcha_enabled(
        {"captcha": {"enabled": False}}, environ={"CAPTCHA_ENABLED": "true"}
    )
    # empty means unset
    assert not captcha_enabled(
        {"captcha": {"enabled": False}}, environ={"CAPTCHA_ENABLED": ""}
    )


@needs_example("content/topp_workflow_parameter.py")
def test_workflow_page_without_captcha(monkeypatch, tmp_path):
    monkeypatch.setenv("CAPTCHA_ENABLED", "false")
    app = _online("content/topp_workflow_parameter.py", monkeypatch, tmp_path)
    app.run(timeout=30)
    assert not app.exception
    assert app.session_state["controllo"] is True
    assert not any("robot" in t.value for t in app.title)
