"""
Describe experiment fills the samples' groups from their file names, so a
study imported from PRIDE (A_1 ... F_12, UC_1 ...) starts with its conditions
instead of every file without one.
"""
import ast
import os
import sys

PROJECT_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.append(PROJECT_ROOT)

from src.workflow.InputFolders import design_rows  # noqa: E402


def test_configure_asks_for_groups_from_names():
    tree = ast.parse(open(os.path.join(PROJECT_ROOT, "src", "WorkflowTest.py")).read())
    calls = [
        n for n in ast.walk(tree)
        if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "experimental_design"
    ]
    assert calls
    for call in calls:
        kw = {k.arg: k.value for k in call.keywords}
        assert isinstance(kw.get("suggest"), ast.Constant) and kw["suggest"].value is True


def test_study_names_give_their_groups():
    groups = ["A", "B", "C", "D", "E", "F", "UC", "YC"]
    files = [f"UPS1_{g}-{i}.mzML" for g in groups for i in range(1, 13)]
    rows = design_rows(files, {}, suggest=True)
    assert len(rows) == len(files)
    got = {}
    for r in rows.values():
        got.setdefault(r.group, []).append(r.replicate)
    assert len(got) == len(groups)
    assert all(sorted(reps) == list(range(1, 13)) for reps in got.values())
