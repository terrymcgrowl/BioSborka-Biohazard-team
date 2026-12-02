"""Web interface: helpers and an end-to-end click-through with Streamlit's AppTest (demo set01 -> run -> tabs)."""
from __future__ import annotations

import io
import zipfile
from pathlib import Path

import pytest

from patentgen.ui.helpers import (demo_sets, detect_assays, save_uploads, stage_of, suggest_bins, zip_outputs)

REPO = Path(__file__).resolve().parents[1]
APP = REPO / "src/patentgen/ui/app.py"


def test_stage_of() -> None:
    assert stage_of("[markush] narrow=12/12") == "markush"
    assert stage_of("[claims-tree] skipped") == "claims-tree"
    assert stage_of("Compounds found: 12") is None


def test_demo_sets_lists_repo_data_and_extra_folder(tmp_path: Path) -> None:
    empty = tmp_path / "empty"
    empty.mkdir()
    mine = tmp_path / "mine"
    mine.mkdir()
    (mine / "a.sdf").write_text("x")
    sets = demo_sets(REPO / "data", [empty, mine, tmp_path / "missing"])
    assert any(v == mine for v in sets.values())
    assert all(v != empty for v in sets.values())
    assert REPO / "data/set01_wo2023083285/clean/inputs" in sets.values()
    assert REPO / "data/set02_chembl3638592/messy/inputs" in sets.values()


def test_save_uploads_layout_and_zip_slip(tmp_path: Path) -> None:
    buf = io.BytesIO()
    with zipfile.ZipFile(buf, "w") as zf:
        zf.writestr("synthesis/c1.txt", "text")
        zf.writestr("../evil.txt", "no")
    written = save_uploads(tmp_path / "in", {
        "structures": [("s.sdf", b"sdf")], "activity": [("../../act.csv", b"a,b")],
        "synthesis": [("c2.txt", b"t")], "protocols": [("p.docx", b"d"), ("all.zip", buf.getvalue())]})
    assert sorted(written) == ["act.csv", "bio_protocols/p.docx", "s.sdf", "synthesis/c1.txt", "synthesis/c2.txt"]
    assert not (tmp_path / "evil.txt").exists()


def test_detect_and_suggest_bins() -> None:
    class R:
        def __init__(self, a, v):
            self.assay_id, self.value = a, v

    found = detect_assays([R("b", 1), R("a", 2), R("a", 3), R("c", None)])
    assert found == {"a": 2, "b": 1}
    assert suggest_bins(found, "A: <1; B: >=1") == "a=A: <1; B: >=1\nb=A: <1; B: >=1"


def test_zip_outputs(tmp_path: Path) -> None:
    (tmp_path / "x.txt").write_text("1")
    data = zip_outputs({"x": tmp_path / "x.txt", "gone": tmp_path / "nope.txt"})
    assert zipfile.ZipFile(io.BytesIO(data)).namelist() == ["x.txt"]


def test_app_runs_demo_end_to_end(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    testing = pytest.importorskip("streamlit.testing.v1")
    monkeypatch.setenv("PATENTGEN_INPUT", str(tmp_path / "no-input"))
    at = testing.AppTest.from_file(str(APP), default_timeout=180)
    at.run()
    assert not at.exception
    at.selectbox[0].set_value(next(o for o in at.selectbox[0].options if "set01" in o and "чист" in o)).run()
    assert "usp1_ic50=" in at.text_area[0].value
    next(b for b in at.button if b.label == "Сформировать заявку").click().run()
    assert not at.exception, at.exception
    assert not at.error, [e.value for e in at.error]
    labels = {m.label: m.value for m in at.metric}
    assert labels["Соединений"] == "12"
    assert labels["Покрытие формулой"] == "12/12"
    assert [t.label for t in at.tabs][:2] == ["Обзор", "Формула и текст"]
