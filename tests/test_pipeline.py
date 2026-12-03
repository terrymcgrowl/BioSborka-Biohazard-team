"""J1: end-to-end run of patentgen.pipeline on set01 (offline; the LLM is a FakeProvider)."""
from __future__ import annotations

from pathlib import Path

import docx

from patentgen import llm
from patentgen.pipeline import main, parse_bins, run

SET01 = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285" / "clean" / "inputs"
BINS = "usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000"


def _fake_client(tmp_path: Path) -> llm.LLMClient:
    def respond(messages):  # polish: echo the paragraph unchanged; JSON requests: empty answer
        msg = messages[-1]["content"]
        return msg.split("TEXT:\n", 1)[1] if "TEXT:\n" in msg else '{"proposals": []}'
    return llm.LLMClient(llm.FakeProvider(respond), "fake-model", tmp_path / "cache")


def _headings(path: Path) -> list[str]:
    return [p.text for p in docx.Document(str(path)).paragraphs if p.style.name == "Heading 1"]


def test_run_set01_end_to_end_with_fake_llm(tmp_path: Path) -> None:
    res = run(SET01, tmp_path, bins=parse_bins([BINS]), llm=_fake_client(tmp_path), polish=True,
              target="USP1", disease="cancer", log=lambda s: None)
    assert len(res.draft.compounds) == 12
    assert sorted(c.patent_number for c in res.draft.compounds) == list(range(1, 13))  # gapless
    assert all(m.coverage == 1.0 for m in res.variants.metrics.values())
    assert res.draft.claims and res.draft.claims[0].text.startswith("A compound of Formula (I)")
    assert not [i for i in res.issues if i.severity == "error"]
    h = _headings(res.outputs["docx"])
    assert h[:6] == ["Table of Contents", "Technical Field", "Summary", "Detailed Description", "Examples", "Claims"]
    assert "Examiner Objections (drafting aid)" in h and "Traceability appendix" in h
    # clean copy for filing: no review material, placeholders drawn, abstract at the end
    app = docx.Document(str(res.outputs["application"]))
    ha = [p.text for p in app.paragraphs if p.style.name == "Heading 1"]
    assert ha == ["Technical Field", "Summary", "Detailed Description", "Examples", "What is claimed is:", "Abstract"]
    text = "\n".join(p.text for p in app.paragraphs)
    assert "{{" not in text and "## " not in text and "Review notes" not in text
    assert app.inline_shapes  # formula and structures are pictures
    for k in ("claims", "sar_table", "activity", "report", "examiner_objections"):
        assert res.outputs[k].exists(), k


def test_cli_run_and_bins_file(tmp_path: Path, capsys) -> None:
    bins = tmp_path / "bins.txt"
    bins.write_text("# assay=spec\n" + BINS + "\n", "utf-8")
    assert main(["run", "--input", str(SET01), "--out", str(tmp_path / "out"), "--bins", str(bins),
                 "--markush", "narrow"]) == 0
    out = capsys.readouterr().out
    assert "Compounds found:       12" in out and "<- claim 1" in out
    assert (tmp_path / "out" / "draft.docx").exists()


def test_no_markush_still_writes_docx(tmp_path: Path) -> None:
    res = run(SET01, tmp_path, no_markush=True, log=lambda s: None)
    assert res.variants is None and res.outputs["docx"].exists()


def test_ui_app_compiles_and_demo_folders_exist() -> None:
    """B5 smoke test: the Streamlit app runs on import, so only compile it and check the demo paths."""
    import ast

    src = Path(__file__).resolve().parents[1] / "src/patentgen/ui/app.py"
    tree = compile(src.read_text("utf-8"), str(src), "exec", ast.PyCF_ONLY_AST)
    assert tree is not None
    repo = src.resolve().parents[3]
    assert (repo / "data/set01_wo2023083285/clean/inputs").is_dir()
