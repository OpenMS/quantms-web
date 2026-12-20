"""A file Percolator cannot rescore on its own gets the model of the other files.

execution() runs PercolatorAdapter with allow_failed=True. When it fails on a
file (a blank, a run with too few matches to learn from), a model is learned on
the files that were rescored (-weights) and applied to the failed file
(-init_weights, -static, -override), with the weights put in that file's own
feature columns when its charge range differs. A file that fails that too, or
whose features the model cannot be mapped onto, is dropped from every list
the next steps take, so IDFilter and ProteomicsLFQ get only the files that were
rescored. The tools are faked; the run stops at ProteomicsLFQ, whose inputs are
what the test checks.
"""
from pathlib import Path
from types import SimpleNamespace

import pandas as pd

# Imported inside the test, as in test_search_batches.py.


FEATURES = ["mass", "peplen", "{charges}", "enzN", "enzC", "enzInt", "dm", "absdm", "score"]


def feature_names(charges):
    lo, hi = charges
    names = []
    for f in FEATURES:
        names += [f"charge{c}" for c in range(lo, hi + 1)] if f == "{charges}" else [f]
    return names


class FakeParameters:
    """params.json as ParameterManager reads and writes it back."""

    def __init__(self, stored):
        self.stored = stored

    def read_parameters_strict(self):
        import copy

        return copy.deepcopy(self.stored)

    def write_parameters(self, params):
        self.stored = params


class FakeExecutor:
    def __init__(
        self, percolator_fails, static_fails=(), training_fails=False, file_charges=None, again_fails=(),
        progress=None, flags=("post_processing_tdc",),
    ):
        self.progress = progress  # a real RunProgress, or None
        self.parameter_manager = FakeParameters({"_flag_params": {"PercolatorAdapter": list(flags)}})
        self.percolator_fails = percolator_fails
        self.static_fails = set(static_fails)  # file names the model of the others fails on
        self.training_fails = training_fails
        self.training_charges = (2, 4)
        self.file_charges = file_charges or {}  # file name -> (lowest, highest) charge
        self.again_fails = set(again_fails)  # file names the reapplied model fails on
        self.failed = []
        self.calls = []

    def convert_to_mzml(self, files):
        return list(files)

    def run_topp(self, tool, io, params=None, tool_instance_name=None, allow_failed=False):
        params = params or {}
        # What run_topp() passes as a bare switch: a flag params.json lists
        stored = self.parameter_manager.stored.get("_flag_params", {}).get(tool, [])
        self.calls.append((tool, io, allow_failed, params, [k for k in params if k in stored]))
        self.failed = []
        ok = self._run(tool, io, params, allow_failed)
        if self.progress is not None:
            inputs = io.get("in") or [""]
            labels = [Path(f).name if isinstance(f, str) else f"{len(f)} files" for f in inputs]
            from src.workflow.processing_report import command_io

            provenance = {"kind": "topp", "program": tool, "version": "3.6.0",
                          "params": dict(params), "io": command_io(io, len(labels))}
            step = self.progress.start_step(tool, labels, allow_failed=allow_failed, provenance=provenance)
            failed = set(self.failed) if ok or allow_failed else set(range(len(labels)))
            for i in range(len(labels)):
                self.progress.file_finished(step, i, ok=i not in failed, returncode=1 if i in failed else 0)
            self.progress.end_step(step)
        return ok

    def _run(self, tool, io, params, allow_failed):
        if tool != "PercolatorAdapter":
            return tool != "ProteomicsLFQ"  # stop the run there
        if "weights" in io:  # learn the model of the other files
            if self.training_fails:
                return False
            names = feature_names(self.training_charges)
            raw = "\t".join(str(0.1 * (k + 1)) for k in range(len(names) + 1))
            Path(io["weights"][0]).write_text(
                "# weights\n" + "\t".join(names + ["m0"]) + "\n" + raw + "\n" + raw + "\n"
            )
            return True
        if params.get("static") and "out_pin" in io:  # apply it to the failed files
            for f, pin in zip(io["in"], io["out_pin"]):
                charges = self.file_charges.get(Path(f).name, self.training_charges)
                header = ["SpecId", "Label", "ScanNr", "ExpMass", "CalcMass"] + feature_names(charges)
                Path(pin).write_text("\t".join(header + ["Peptide", "Proteins"]) + "\n")
            self.failed = [i for i, f in enumerate(io["in"]) if Path(f).name in self.static_fails]
        elif params.get("static"):  # applied again with the weights aligned by name
            self.failed = [i for i, f in enumerate(io["in"]) if Path(f).name in self.again_fails]
        else:
            self.failed = list(self.percolator_fails)
        self._write_outputs(io["out"])
        return allow_failed and len(self.failed) < len(io["in"])

    def _write_outputs(self, outputs):
        """Write each command's result, as PercolatorAdapter would; a failed one too
        (a tool that dies late may leave its output behind)."""
        for out in outputs:
            Path(out).parent.mkdir(parents=True, exist_ok=True)
            Path(out).write_text("<IdXML/>\n")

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
    return next(c[1] for c in wf.executor.calls if c[0] == tool)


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
    assert "percolator_results" not in applied[1]["out"][0]  # staged, moved once accepted
    assert applied[3]["init_weights"] == weights
    assert applied[3]["static"] is True
    assert applied[3]["override"] is True  # keep the model on a file with few confident matches
    assert applied[3]["decoy_pattern"] == "DECOY_"
    assert len(_percolator_calls(wf)) == 3  # same features: no second application

    # So no file is left out
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == names


def test_static_is_passed_as_a_flag():
    """-static and -override take no value: the PercolatorAdapter widget declares them flags."""
    from src.WorkflowTest import PERCOLATOR_FLAGS

    source = Path("src/WorkflowTest.py").read_text(encoding="utf-8")
    assert "flag_parameters=PERCOLATOR_FLAGS" in source
    assert {"post_processing_tdc", "static", "override"} <= set(PERCOLATOR_FLAGS)


def test_flags_are_stored_before_the_model_is_applied(tmp_path, monkeypatch):
    """A params.json written before -static and -override were flags lists only
    post_processing_tdc; run_topp() would pass them as "-static true"."""
    wf, _ = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1], file_charges={"Blank_prose.idXML": (2, 3)}
    )
    wf.execution()
    stored = wf.executor.parameter_manager.stored["_flag_params"]["PercolatorAdapter"]
    assert {"post_processing_tdc", "static", "override"} <= set(stored)
    _, _, applied, again = _percolator_calls(wf)
    assert set(applied[4]) == {"static", "override"}  # passed as bare switches
    assert set(again[4]) == {"static", "override"}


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


def test_a_file_with_other_charges_gets_the_weights_by_name(tmp_path, monkeypatch):
    """The blank's matches have charges 2 to 3, the model was learned on 2 to 4."""
    from src import percolator_weights

    wf, names = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1], file_charges={"Blank_prose.idXML": (2, 3)}
    )
    wf.execution()
    _, training, applied, again = _percolator_calls(wf)
    assert [Path(f).name for f in again[1]["in"]] == ["Blank_prose.idXML"]
    assert [Path(f).name for f in again[1]["out"]] == ["Blank_per.idXML"]
    assert again[3]["static"] is True and again[3]["override"] is True
    model_names, model_raw = percolator_weights.read_weights(training[1]["weights"][0])
    blank_names, blank_raw = percolator_weights.read_weights(again[1]["init_weights"][0])
    assert blank_names == feature_names((2, 3))
    model = dict(zip(model_names + ["m0"], model_raw))
    assert blank_raw == [model[n] for n in blank_names + ["m0"]]  # each weight under its own name
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == names


def test_a_file_with_a_charge_the_model_never_saw_is_left_out(tmp_path, monkeypatch):
    wf, _ = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1], file_charges={"Blank_prose.idXML": (2, 5)}
    )
    wf.execution()
    assert len(_percolator_calls(wf)) == 3  # not applied again
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == ["A_1.mzML", "B_1.mzML"]


def _published(tmp_path):
    return sorted(p.name for p in (tmp_path / "results" / "percolator_results").glob("*.idXML"))


def test_accepted_results_are_moved_into_the_results_folder(tmp_path, monkeypatch):
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1])
    wf.execution()
    assert _published(tmp_path) == ["A_1_per.idXML", "B_1_per.idXML", "Blank_per.idXML"]
    assert not list((tmp_path / "results" / "percolator_model" / "staged").glob("*"))


def test_a_rejected_file_leaves_no_result_behind(tmp_path, monkeypatch):
    """The viewers read every idXML of the results folder, not the lists the next steps get."""
    wf, _ = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1], file_charges={"Blank_prose.idXML": (2, 5)}
    )
    wf.execution()
    assert _published(tmp_path) == ["A_1_per.idXML", "B_1_per.idXML"]
    assert not list((tmp_path / "results" / "percolator_model" / "staged").glob("*"))


def test_a_file_the_reapplied_model_fails_on_leaves_no_result_behind(tmp_path, monkeypatch):
    wf, _ = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1],
        file_charges={"Blank_prose.idXML": (2, 3)}, again_fails=["Blank_prose.idXML"],
    )
    wf.execution()
    assert len(_percolator_calls(wf)) == 4  # applied, then applied again by name
    assert _published(tmp_path) == ["A_1_per.idXML", "B_1_per.idXML"]
    lfq = _inputs(wf, "ProteomicsLFQ")
    assert [Path(f).name for f in lfq["in"][0]] == ["A_1.mzML", "B_1.mzML"]


def test_a_file_the_model_fails_on_leaves_no_result_behind(tmp_path, monkeypatch):
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1], static_fails=["Blank_prose.idXML"])
    wf.execution()
    assert _published(tmp_path) == ["A_1_per.idXML", "B_1_per.idXML"]


def test_no_result_left_behind_when_the_training_fails(tmp_path, monkeypatch):
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1], training_fails=True)
    wf.execution()
    assert _published(tmp_path) == ["A_1_per.idXML", "B_1_per.idXML"]


def _progress(tmp_path):
    from src.workflow.progress import RunProgress, failures, read_progress

    progress = RunProgress(tmp_path)
    progress._update(lambda state: state.setdefault("steps", []))
    return progress, lambda: read_progress(tmp_path), failures


def test_a_rescued_file_is_not_reported_as_left_out(tmp_path, monkeypatch):
    progress, state, failures = _progress(tmp_path)
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1], progress=progress)
    wf.execution()
    assert failures(state(), left_out=True) == []
    per_file = next(s for s in state()["steps"] if s["tool"] == "PercolatorAdapter")
    blank = per_file["files"][1]
    assert blank["status"] == "failed"  # the per-file call did fail on it
    assert blank["recovered"] == "rescored with the model of the other files"
    # The processing report traces the result to the call that wrote it
    alias = state()["aliases"][str(tmp_path / "results" / "percolator_results" / "Blank_per.idXML")]
    assert alias["source"].endswith("staged/Blank_per.idXML")


def test_a_file_that_fails_every_attempt_is_listed_once(tmp_path, monkeypatch):
    progress, state, failures = _progress(tmp_path)
    wf, _ = _workflow(
        tmp_path, monkeypatch, percolator_fails=[1],
        file_charges={"Blank_prose.idXML": (2, 3)}, again_fails=["Blank_prose.idXML"], progress=progress,
    )
    wf.execution()
    left = failures(state(), left_out=True)
    assert [f["file"] for f in left] == ["Blank_prose.idXML"]


def test_the_report_keeps_the_failed_call_and_the_rescue(tmp_path, monkeypatch):
    """The processing report says the per-file call failed and the rescue gave the result."""
    from src.workflow.processing_report import build_report

    progress, state, failures = _progress(tmp_path)
    wf, _ = _workflow(tmp_path, monkeypatch, percolator_fails=[1], progress=progress)
    wf.execution()
    report = build_report(state())
    blank = next(i for i in report["inputs"] if i["name"] == "Blank_prose.idXML")
    percolator = [(c["tool"], c["status"]) for c in blank["calls"] if c["tool"] == "PercolatorAdapter"]
    assert percolator[0] == ("PercolatorAdapter", "failed")
    assert percolator[-1] == ("PercolatorAdapter", "done")  # the model of the other files, applied
    assert failures(state(), left_out=True) == []
