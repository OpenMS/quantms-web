"""The Viewer's large tables are cached without a copy per rerun.

st.cache_data unpickles its value on every hit; for a run of millions of PSMs
that took seconds in each component on every rerun. These loaders use
st.cache_resource, so a second call returns the very same object.
"""
import pandas as pd
import pytest

from src.common import disk_cache
from src.viewer import protein_data
from src.viewer.panels import mass_shifts, qc


def _passthrough(_root, _name, _key, build):
    return build()


def test_protein_tables_are_shared(monkeypatch, tmp_path):
    built = []

    def build(*args):
        built.append(args)
        return (pd.DataFrame({"a": [1]}),) * 3 + ({}, {})

    monkeypatch.setattr(protein_data, "_build_tables", build)
    monkeypatch.setattr(disk_cache, "remember", _passthrough)
    (tmp_path / "a.idXML").write_text("")
    path = str(tmp_path / "a.idXML")
    protein_data._load_tables.clear()
    first = protein_data._load_tables((path,), None, (1.0,), ("a.mzML",), ())
    second = protein_data._load_tables((path,), None, (1.0,), ("a.mzML",), ())
    assert first is second and len(built) == 1


def test_mass_shift_summary_is_shared(monkeypatch, tmp_path):
    monkeypatch.setattr(disk_cache, "remember", _passthrough)
    monkeypatch.setattr(mass_shifts, "psm_mass_shifts", lambda paths, names: pd.DataFrame())
    monkeypatch.setattr(mass_shifts, "mass_shift_summary", lambda psms: (pd.DataFrame(), pd.DataFrame(), psms))
    (tmp_path / "a.idXML").write_text("")
    path = str(tmp_path / "a.idXML")
    mass_shifts.summary.clear()
    assert mass_shifts.summary((path,), (), (1.0,)) is mass_shifts.summary((path,), (), (1.0,))


def test_mass_shift_counts_do_not_read_the_psm_table(monkeypatch, tmp_path):
    """Once the run holds its counts and caches, the Viewer opens without the PSM table."""
    reads = []

    def full(paths, names):
        reads.append(paths)
        return pd.DataFrame({"shift": [0.0]}), pd.DataFrame({"x": [0.0]}), pd.DataFrame({"psm": [1, 2, 3]})

    monkeypatch.setattr(mass_shifts, "_remembered", full)
    run = tmp_path / "run"
    run.mkdir()
    (run / "run.json").write_text("{}")
    idxml = run / "a.idXML"
    idxml.write_text("x")
    args = ((str(idxml),), ("a.mzML",), (1.0,))
    mass_shifts.summary.clear()
    shifts, _histogram, n_psms = mass_shifts.summary(*args)
    assert n_psms == 3 and len(reads) == 1
    mass_shifts.summary.clear()
    assert mass_shifts.summary(*args)[2] == 3 and len(reads) == 1

    cache_dir = tmp_path / "insight"
    loaded = []
    for cache_id in mass_shifts.cache_ids([idxml], (1.0,), shifts).values():
        (cache_dir / cache_id).mkdir(parents=True, exist_ok=True)
    mass_shifts.build_caches(cache_dir, [idxml], (1.0,), shifts, None, lambda: loaded.append(1))
    assert not loaded


def test_qc_table_is_shared(monkeypatch, tmp_path):
    monkeypatch.setattr(qc, "psm_qc_table", lambda path, names: pd.DataFrame({"x": [1]}))
    qc._load_qc_table.clear()
    args = ((str(tmp_path / "a.idXML"),), (1.0,), ())
    assert qc._load_qc_table(*args) is qc._load_qc_table(*args)


def _sources(tmp_path):
    idxml = tmp_path / "results" / "psm_filter" / "a.idXML"
    idxml.parent.mkdir(parents=True)
    idxml.write_text("")
    return protein_data.ProteinSources(
        tmp_path, {}, tmp_path / "results" / "insight_cache", [idxml], None, [idxml], ["a.mzML"], {},
    )


def _tables():
    proteins = pd.DataFrame({"protein": ["P1", "P2"], "contaminant": [False, True]})
    peptides = pd.DataFrame({"protein": ["P1"], "peptide": ["PEPTIDE"]})
    psms = pd.DataFrame(
        {"psm": ["a:0", "a:1"], "accession": ["P1", "P1"], "peptide": ["PEPTIDE", "PEPTIDE"], "file": ["a.mzML"] * 2,
         "scan": [10, 11], "charge": [2, 3]}
    )
    return proteins, peptides, psms, {"P1": [(0, 6)]}, {"P1": ("P1 desc", "PEPTIDEK"), "P9": ("x", "AAA")}


def test_summary_keeps_proteins_without_psms(monkeypatch, tmp_path):
    """The protein table and coverage come from a summary, not from the PSM table."""
    monkeypatch.setattr(disk_cache, "remember", _passthrough)
    built = []
    monkeypatch.setattr(protein_data, "_build_tables", lambda *args: built.append(args) or _tables())
    protein_data._load_tables.clear()
    protein_data._load_summary.clear()
    src = _sources(tmp_path)
    found = protein_data.summary(src)
    assert list(found.proteins["protein"]) == ["P1", "P2"]
    # Only the sequences of proteins with coverage are kept
    assert found.sequences == {"P1": "PEPTIDEK"}
    assert protein_data.protein_count(found) == 1
    assert protein_data.summary(src) is found and len(built) == 1


def test_picked_psm_is_read_from_the_table_cache(monkeypatch, tmp_path):
    """The spectrum reads the picked PSM from the PSM table's cache, not from the full table."""
    pytest.importorskip("openms_insight")
    calls = []
    monkeypatch.setattr(protein_data, "tables", lambda src: calls.append(1) or _tables())
    src = _sources(tmp_path)
    row = protein_data.picked_psm(src, "a:1")
    assert row["scan"] == 11 and row["charge"] == 3 and row["file"] == "a.mzML"
    assert protein_data.picked_psm(src, None) is None
    assert protein_data.picked_psm(src, "a:7") is None


def test_workflow_builds_the_caches_the_viewer_reads(monkeypatch, tmp_path):
    """build_table_caches (run at the end of a run) writes the very caches the Viewer then loads."""
    pytest.importorskip("openms_insight")
    from src.common import insight_tables

    _, _, psms, coverage, entries = _tables()
    proteins = pd.DataFrame({"accession": ["P1", "P2"], "contaminant": [False, True]})
    peptides = pd.DataFrame({"accession": ["P1"], "peptide": ["PEPTIDE"]})
    monkeypatch.setattr(protein_data, "tables", lambda src: (proteins, peptides, psms, coverage, entries))
    monkeypatch.setattr(protein_data, "summary", lambda src: protein_data.ProteinSummary(proteins, coverage, {}))
    src = _sources(tmp_path)
    protein_data.build_table_caches(src)

    def must_not_build():
        raise AssertionError("the Viewer built a table the workflow had cached")

    shown, args = protein_data._protein_table_args(src, proteins)
    for data, table_args in (
        (lambda: shown, args),
        (must_not_build, protein_data._peptide_table_args(src)),
        (must_not_build, protein_data._psm_table_args(src)),
    ):
        insight_tables.insight_table(data, **table_args)
    caches = sorted(p.name.split("-")[0] for p in src.cache_dir.iterdir())
    assert caches == ["protein_peptides", "protein_psms", "proteins"]


def test_spectrum_headers_are_kept_with_the_run(monkeypatch, tmp_path):
    """The mzML header reads of a first PSM spectrum come from the run's cache the second time."""
    from src.common import spectrum_view

    reads = []
    monkeypatch.setattr(spectrum_view, "instrument_of", lambda p: reads.append(("instrument", p)) or "Lumos")
    monkeypatch.setattr(spectrum_view, "isolation_windows", lambda p: reads.append(("windows", p)) or {7: (500.0, 1.0, 1.0)})
    run = tmp_path / "run"
    run.mkdir()
    (run / "run.json").write_text("{}")
    mzml = run / "a.mzML"
    mzml.write_text("x")
    for _ in range(2):
        assert spectrum_view.kept_instrument(str(mzml)) == "Lumos"
        assert spectrum_view.kept_isolation_windows(str(mzml)) == {7: (500.0, 1.0, 1.0)}
    assert len(reads) == 2
