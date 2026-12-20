"""A file Percolator cannot rescore on its own gets the model of the other files.

execution() runs PercolatorAdapter with allow_failed=True. When it fails on a
file (a blank, a run with too few matches to learn from), a model is learned on
the files that were rescored (-weights) and applied to the failed file
(-init_weights, -static). A file that fails that too is dropped from every list
the next steps take, so IDFilter and ProteomicsLFQ get only the files that were
rescored. The tools are faked; the run stops at ProteomicsLFQ, whose inputs are
what the test checks.
"""
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

# Imported inside the test, as in test_search_batches.py.


class FakeExecutor:
    def __init__(self, percolator_fails, static_fails=(), training_fails=False):
        self.percolator_fails = percolator_fails
        self.static_fails = set(static_fails)  # file names the model of the others fails on
        self.training_fails = training_fails
        self.failed = []
        self.calls = []

    def convert_to_mzml(self, files):
        return list(files)

    def run_topp(self, tool, io, params=None, tool_instance_name=None, allow_failed=False):
        params = params or {}
        self.calls.append((tool, io, allow_failed, params))
        self.failed = []
        if tool != "PercolatorAdapter":
            return tool != "ProteomicsLFQ"  # stop the run there
        if "weights" in io:  # learn the model of the other files
            if self.training_fails:
                return False
            Path(io["weights"][0]).write_text("weights")
            return True
        if params.get("static"):  # apply it to the failed files
            self.failed = [i for i, f in enumerate(io["in"]) if Path(f).name in self.static_fails]
            return allow_failed and len(self.failed) < len(io["in"])
        self.failed = list(self.percolator_fails)
        return allow_failed and len(self.failed) < len(io["in"])

    def keep_succeeded(self, values):
        return [v for i, v in enumerate(values) if i not in set(self.failed)]


def _workflow(tmp_path, monkeypatch, percolator_fails, **fake):
    import src.WorkflowTest as module
    from src.WorkflowTest import WorkflowTest

    names = ["A_1.mzML", "Blank.mzML", "B_1.mzML"]
    mzml = [str(tmp_path / n) for n in names]
    wf = object.__new__(WorkflowTest)
    wf.workflow_dir = tmp_path
    wf.params = {"mzML-files": mzml, "fasta-file": str(tmp_path / "db.fasta"), "analysis-mode": "LFQ"}
    wf.logger = SimpleNamespace(log=lambda *a, **k: None)
    wf.executor = FakeExecutor(percolator_fails, **fake)
    wf.file_manager = SimpleNamespace(get_files=lambda files: list(files))
    monkeypatch.setattr(WorkflowTest, "results_dir", property(lambda self: tmp_path / "results"), raising=False)
    monkeypatch.setattr(wf, "prepare_search_database", lambda fasta: (tmp_path / "db.fasta", "DECOY_"), raising=False)
    monkeypatch.setattr(wf, "run_search", lambda *a, **k: True, raising=False)
    monkeypatch.setattr(wf, "search_tolerance", lambda inst: (20.0, True), raising=False)
    monkeypatch.setattr(wf, "_has_identifications", lambda files, stage: True, raising=False)
    monkeypatch.setattr(wf, "add_prediction_features", lambda results, mz, inst: list(results), raising=False)
    monkeypatch.setattr(
        wf, "filter_psms",
        lambda i, o, **k: wf.executor.calls.append(("IDFilter", {"in": i, "out": o}, False, {})) or True,
        raising=False,
    )
    monkeypatch.setattr(module, "write_spectra_cache", lambda *a, **k: None)
    monkeypatch.setattr(module, "build_psm_views", lambda *a, **k: True)
    monkeypatch.setattr(
        module, "load_design",
        lambda wd, files: pd.DataFrame({"file": [Path(f).name for f in files], "fraction": 1}),
    )
    monkeypatch.setattr(module, "is_fractionated", lambda design: False)
    return wf, names


def _inputs(wf, tool):
    return next(io for t, io, _, _ in wf.executor.calls if t == tool)


def _percolator_calls(wf):
    return [c for c in wf.executor.calls if c[0] == "PercolatorAdapter"]


def test_a_file_percolator_cannot_learn_from_gets_the_model_of_the_others(tmp_path, monkeypatch):
    wf, names = _workflow(tmp_path, monkeypatch, percolator_fails=[1])
    assert wf.execution() is False  # the fake ProteomicsLFQ stops the run

    per_file, training, applied = _percolator_calls(wf)
    assert per_file[2] is True  # allow_failed
    # One model learned on the two files that were rescored, in one command
    assert [Path(f).name for f in training[1]["in"][0]] == ["A_1_prose.idXML", "B_1_prose.idXML"]
    weights = training[1]["weights"][0]
    # ... applied without training to the file that failed, into its own result
    assert [Path(f).name for f in applied[1]["in"]] == ["Blank_prose.idXML"]
    assert [Path(f).name for f in applied[1]["out"]] == ["Blank_per.idXML"]
    assert applied[3]["init_weights"] == weights
    assert applied[3]["static"] is True
    assert applied[3]["decoy_pattern"] == "DECOY_"

    # So no file is left out
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == names


def test_static_is_passed_as_a_flag():
    """-static takes no value: the PercolatorAdapter widget declares it a flag."""
    source = Path("src/WorkflowTest.py").read_text(encoding="utf-8")
    assert 'flag_parameters=["post_processing_tdc", "static"]' in source


def test_no_model_when_the_training_fails(tmp_path, monkeypatch):
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1], training_fails=True)
    wf.execution()
    assert len(_percolator_calls(wf)) == 2  # no attempt to apply a model
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == ["A_1.mzML", "B_1.mzML"]


def test_the_file_percolator_fails_on_is_left_out(tmp_path, monkeypatch):
    wf, names = _workflow(tmp_path, monkeypatch, percolator_fails=[1], static_fails=["Blank_prose.idXML"])
    assert wf.execution() is False  # the fake ProteomicsLFQ stops the run

    percolator = _percolator_calls(wf)[0]
    assert percolator[2] is True  # allow_failed
    assert len(percolator[1]["in"]) == 3
    assert len(_percolator_calls(wf)) == 3  # model learned on the others, tried on the blank

    idfilter = _inputs(wf, "IDFilter")
    assert [Path(f).name for f in idfilter["in"]] == ["A_1_per.idXML", "B_1_per.idXML"]
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == ["A_1.mzML", "B_1.mzML"]
    assert [Path(f).name for f in lfq["ids"][0]] == ["A_1_filter.idXML", "B_1_filter.idXML"]


def test_every_file_kept_when_percolator_succeeds(tmp_path, monkeypatch):
    wf, names = _workflow(tmp_path, monkeypatch, percolator_fails=[])
    wf.execution()
    assert len(_percolator_calls(wf)) == 1
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == names


def test_run_stops_when_percolator_fails_on_every_file(tmp_path, monkeypatch):
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[0, 1, 2])
    assert wf.execution() is False
    assert len(_percolator_calls(wf)) == 1  # no other file to learn a model from
    assert not any(c[0] == "IDFilter" for c in wf.executor.calls)
