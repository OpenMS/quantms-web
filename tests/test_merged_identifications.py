"""A run's final identifications are also written as one idXML for the study.

merge_identifications() runs IDMerger over the filtered idXML of every file
into results/identifications/all-files.idXML. It is an export: one file needs
no merging, and a failing IDMerger is logged without failing the run. The tool
is faked; the test checks what it is given and what is kept.
"""
from pathlib import Path
from types import SimpleNamespace


class FakeExecutor:
    def __init__(self, succeeds=True, writes=True):
        self.succeeds, self.writes, self.calls = succeeds, writes, []

    def run_topp(self, tool, io, params=None, tool_instance_name=None, allow_failed=False):
        self.calls.append((tool, io))
        if self.writes:
            Path(io["out"][0]).write_text("<IdXML/>")
        return self.succeeds


def _workflow(tmp_path, monkeypatch, executor):
    from src.WorkflowTest import WorkflowTest

    wf = object.__new__(WorkflowTest)
    wf.workflow_dir = tmp_path
    wf.params = {}
    wf.logs = []
    wf.logger = SimpleNamespace(log=lambda message, *a, **k: wf.logs.append(message))
    wf.executor = executor
    monkeypatch.setattr(WorkflowTest, "results_dir", property(lambda self: tmp_path / "results"), raising=False)
    return wf


def _idxml(tmp_path, *names):
    folder = tmp_path / "results" / "psm_filter"
    folder.mkdir(parents=True, exist_ok=True)
    paths = [folder / n for n in names]
    for p in paths:
        p.write_text("<IdXML/>")
    return [str(p) for p in paths]


def test_every_file_goes_into_one_idxml(tmp_path, monkeypatch):
    from src.WorkflowTest import MERGED_IDS

    files = _idxml(tmp_path, "A_1_filter.idXML", "B_1_filter.idXML", "C_1_filter.idXML")
    wf = _workflow(tmp_path, monkeypatch, FakeExecutor())
    out = wf.merge_identifications(files)

    assert out == tmp_path / "results" / MERGED_IDS and out.is_file()
    ((tool, io),) = wf.executor.calls
    assert tool == "IDMerger"
    assert io == {"in": [files], "out": [str(out)]}  # one command over all files


def test_one_file_is_not_merged(tmp_path, monkeypatch):
    files = _idxml(tmp_path, "A_1_filter.idXML")
    wf = _workflow(tmp_path, monkeypatch, FakeExecutor())
    assert wf.merge_identifications(files + [str(tmp_path / "missing.idXML")]) is None
    assert wf.executor.calls == []


def test_a_failure_leaves_no_file_and_does_not_raise(tmp_path, monkeypatch):
    from src.WorkflowTest import MERGED_IDS

    files = _idxml(tmp_path, "A_1_filter.idXML", "B_1_filter.idXML")
    wf = _workflow(tmp_path, monkeypatch, FakeExecutor(succeeds=False))
    assert wf.merge_identifications(files) is None
    assert not (tmp_path / "results" / MERGED_IDS).exists()
    assert any("Could not merge" in line for line in wf.logs)


def test_an_exception_is_logged(tmp_path, monkeypatch):
    class Broken(FakeExecutor):
        def run_topp(self, *a, **k):
            raise OSError("IDMerger not found")

    files = _idxml(tmp_path, "A_1_filter.idXML", "B_1_filter.idXML")
    wf = _workflow(tmp_path, monkeypatch, Broken())
    assert wf.merge_identifications(files) is None
    assert any("IDMerger not found" in line for line in wf.logs)


def test_both_paths_of_the_workflow_merge():
    source = Path("src/WorkflowTest.py").read_text(encoding="utf-8")
    assert "self.merge_identifications(filter_results)" in source  # label-free
    assert "self.merge_identifications(psm_filtered)" in source  # isobaric
