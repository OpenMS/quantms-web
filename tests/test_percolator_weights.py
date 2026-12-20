"""Mapping a Percolator model onto a file whose features are other columns."""
import pytest

from src import percolator_weights as pw

BASE = ["mass", "peplen"]
TAIL = ["enzN", "enzC", "enzInt", "dm", "absdm"]


def names(lo, hi):
    return BASE + [f"charge{c}" for c in range(lo, hi + 1)] + TAIL


def write_model(path, feats, raw, folds=3):
    lines = []
    for f in range(folds):
        lines.append("\t".join(feats + ["m0"]))
        lines.append("\t".join(str(v * 10) for v in raw))  # normalized, not used
        lines.append("\t".join(str(v + f) for v in raw))
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")


def write_pin(path, feats):
    header = ["SpecId", "Label", "ScanNr", "ExpMass", "CalcMass"] + feats + ["Peptide", "Proteins"]
    path.write_text("\t".join(header) + "\n", encoding="utf-8")


def positional_score(weights_names, raw, row):
    """What Percolator computes: the n-th weight times the n-th column."""
    return sum(w * row[c] for w, c in zip(raw[:-1], weights_names)) + raw[-1]


def test_read_weights_takes_the_first_folds_raw_line(tmp_path):
    feats = names(2, 4)
    raw = [0.1 * (k + 1) for k in range(len(feats) + 1)]
    write_model(tmp_path / "w.tsv", feats, raw)
    got_names, got_raw = pw.read_weights(tmp_path / "w.tsv")
    assert got_names == feats
    assert got_raw == pytest.approx(raw)


def test_read_weights_rejects_a_file_without_intercept(tmp_path):
    (tmp_path / "w.tsv").write_text("a\tb\n1\t2\n1\t2\n", encoding="utf-8")
    with pytest.raises(pw.IncompatibleFeatures):
        pw.read_weights(tmp_path / "w.tsv")


def test_pin_features_drops_ids_metadata_and_trailing_columns(tmp_path):
    write_pin(tmp_path / "a.pin", names(2, 3))
    assert pw.pin_features(tmp_path / "a.pin") == names(2, 3)


@pytest.mark.parametrize("target", [(2, 3), (3, 4), (3, 5)])
def test_aligned_weights_score_like_the_model_by_name(tmp_path, target):
    model = names(2, 5)
    raw = [0.1 * (k + 1) for k in range(len(model) + 1)]
    feats = names(*target)
    aligned = pw.align(model, raw, feats)
    row = {c: float(i + 1) for i, c in enumerate(feats)}
    by_name = sum(raw[model.index(c)] * row[c] for c in feats) + raw[-1]
    assert positional_score(feats, aligned, row) == pytest.approx(by_name)
    # the model file as it is would score something else
    assert positional_score(feats, raw[: len(feats)] + [raw[-1]], row) != pytest.approx(by_name)


def test_a_charge_the_model_never_saw_is_refused():
    model = names(2, 4)
    with pytest.raises(pw.IncompatibleFeatures, match="charge5"):
        pw.align(model, [0.0] * (len(model) + 1), names(2, 5))


def test_a_non_charge_feature_on_one_side_is_refused():
    model = names(2, 4)
    target = names(2, 4) + ["extra"]
    with pytest.raises(pw.IncompatibleFeatures, match="extra"):
        pw.align(model, [0.0] * (len(model) + 1), target)


def test_weights_for_writes_nothing_when_the_columns_match(tmp_path):
    feats = names(2, 4)
    write_model(tmp_path / "w.tsv", feats, [1.0] * (len(feats) + 1))
    write_pin(tmp_path / "a.pin", feats)
    assert pw.weights_for(tmp_path / "w.tsv", tmp_path / "a.pin", tmp_path / "out.tsv") is False
    assert not (tmp_path / "out.tsv").exists()


def test_weights_for_writes_a_file_init_weights_reads(tmp_path):
    model = names(2, 4)
    raw = [0.1 * (k + 1) for k in range(len(model) + 1)]
    write_model(tmp_path / "w.tsv", model, raw)
    write_pin(tmp_path / "a.pin", names(2, 3))
    assert pw.weights_for(tmp_path / "w.tsv", tmp_path / "a.pin", tmp_path / "out.tsv")
    got_names, got_raw = pw.read_weights(tmp_path / "out.tsv")
    assert got_names == names(2, 3)
    assert got_raw == pytest.approx(pw.align(model, raw, names(2, 3)))
