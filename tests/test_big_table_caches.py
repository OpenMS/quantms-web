"""The Viewer's large tables are cached without a copy per rerun.

st.cache_data unpickles its value on every hit; for a run of millions of PSMs
that took seconds in each component on every rerun. These loaders use
st.cache_resource, so a second call returns the very same object.
"""
import pandas as pd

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


def test_qc_table_is_shared(monkeypatch, tmp_path):
    monkeypatch.setattr(qc, "psm_qc_table", lambda path, names: pd.DataFrame({"x": [1]}))
    qc._load_qc_table.clear()
    args = ((str(tmp_path / "a.idXML"),), (1.0,), ())
    assert qc._load_qc_table(*args) is qc._load_qc_table(*args)
