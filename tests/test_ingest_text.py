"""A2: free-text ingest (synthesis notes, assay protocols): block splitting, LLM extraction + verification."""
import json
from pathlib import Path

import docx
import pytest

from patentgen.ingest.text import classify_text, read_text_file
from patentgen.llm import FakeProvider, LLMClient

SYN1 = ("To a solution of 4-aminophenol (0.5 g) in water was added acetic anhydride (0.5 mL). The mixture was "
        "stirred at rt for 1 h to give the desired product (0.4 g, 58%) as a white solid.")
SYN2 = "LCMS: Retention time: 0.9 min, (M+H)+ = 152.1, method A. 1H NMR (400 MHz, DMSO-d6): d 9.6 (s, 1H), 2.0 (s, 3H)."


def make_docx(path: Path, sections):
    d = docx.Document()
    for head, *paras in sections:
        d.add_heading(head, level=1)
        for p in paras:
            d.add_paragraph(p)
    d.save(str(path))


def make_txt(path: Path, sections):
    path.write_text("\n\n".join(f"{h}\n\n" + "\n\n".join(ps) for h, *ps in sections) + "\n", encoding="utf-8")


def llm_with(tmp_path, responder, tag="c") -> tuple[LLMClient, FakeProvider]:
    prov = FakeProvider(responder)  # separate cache dir per client: the disk cache would replay old answers
    return LLMClient(prov, "m", tmp_path / f"cache_{tag}"), prov


@pytest.mark.parametrize("maker,ext", [(make_docx, "docx"), (make_txt, "txt")])
def test_blocks_per_compound_without_llm(tmp_path, maker, ext):
    f = tmp_path / f"notes.{ext}"
    maker(f, [("CPD-007", "N-(4-hydroxyphenyl)acetamide", SYN1, SYN2),
              ("Example 12", "ethyl 1-methyl-1H-pyrrole-2-carboxylate", "Stirred 3 h to give the product (0.9 g, 80%).")])
    syn, prot, issues = read_text_file(f, kind="synthesis", root=tmp_path)
    assert prot == [] and not [i for i in issues if i.severity == "error"]
    assert [s.compound_ref for s in syn] == ["CPD-007", "Example 12"]  # copied exactly, not normalised
    assert syn[0].compound_id is None
    assert "N-(4-hydroxyphenyl)acetamide" in syn[0].text and SYN1 in syn[0].text and "Example 12" not in syn[0].text
    assert syn[0].source.file == f"notes.{ext}" and syn[0].source.location
    assert syn[0].analytics["mh"] == [152.1]  # deterministic LCMS extraction
    assert syn[0].yield_pct is None  # no LLM: nothing guessed


def test_short_product_name_is_not_mistaken_for_a_heading(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("CPD-1", "4-aminophenol", "ethyl acetate", SYN1)])
    syn, _, _ = read_text_file(f, kind="synthesis", root=tmp_path)
    assert [s.compound_ref for s in syn] == ["CPD-1"] and "4-aminophenol" in syn[0].text


def test_intermediate_blocks_are_kept_and_marked(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("Intermediate A", "4-aminophenol", SYN1), ("cmpd 3", SYN2)])
    syn, _, _ = read_text_file(f, kind="synthesis", root=tmp_path)
    assert [(s.compound_ref, s.analytics.get("block_kind")) for s in syn] == [
        ("Intermediate A", "intermediate"), ("cmpd 3", None)]


def test_russian_headings(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("Соединение 1", "Перемешивал 16 ч. Получил 82,10 г продукта, выход 53%."),
                 ("Соединение 2", "Получил 30 мг соединения 2, выход 39%.")])
    syn, _, _ = read_text_file(f, kind="synthesis", root=tmp_path)
    assert [s.compound_ref for s in syn] == ["Соединение 1", "Соединение 2"]


def test_file_without_headings_needs_a_verified_reference(tmp_path):
    f = tmp_path / "n.txt"
    f.write_text("Preparation of Compound 5. " + SYN1 + "\n", encoding="utf-8")
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path)
    assert syn == [] and [i.code for i in issues if i.severity == "warning"] == ["block_without_compound_ref"]
    llm, _ = llm_with(tmp_path, lambda m: json.dumps({"compound_ref": "Compound 5", "yield_pct": None, "analytics": {}}))
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    assert [s.compound_ref for s in syn] == ["Compound 5"]
    llm, _ = llm_with(tmp_path, lambda m: json.dumps({"compound_ref": "Compound 99", "yield_pct": None, "analytics": {}}), tag="d")
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    assert syn == [] and any(i.code == "block_without_compound_ref" for i in issues)  # ref not present in the text


# ---------------------------------------------------------------- LLM extraction + verification
def test_llm_yield_and_analytics_are_verified_against_the_text(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("CPD-1", SYN1, SYN2), ("CPD-2", "Stirred overnight to give 0.9 g (80%).")])

    def responder(messages):
        user = messages[-1]["content"]
        if "4-aminophenol" in user:  # block 1: good yield, one real and one invented analytics value
            return json.dumps({"compound_ref": "CPD-1", "yield_pct": 58,
                               "analytics": {"lcms": "(M+H)+ = 152.1", "melting_point": "168-170 C"}})
        return json.dumps({"compound_ref": "CPD-2", "yield_pct": 95, "analytics": {}})  # 95% is not in the text

    llm, prov = llm_with(tmp_path, responder)
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    assert len(prov.calls) == 2 and set(prov.temperatures) == {0}
    s1, s2 = syn
    assert s1.yield_pct == 58
    assert s1.analytics["lcms"] == "(M+H)+ = 152.1" and "melting_point" not in s1.analytics
    assert s2.yield_pct is None
    codes = sorted(i.code for i in issues if i.severity == "warning")
    assert codes == ["analytics_not_verified", "yield_not_verified"]
    assert "Never infer" in prov.calls[0][0]["content"]  # extraction system prompt forbids inference


def test_prompt_contains_the_block_text_and_schema(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("CPD-1", SYN1)])
    llm, prov = llm_with(tmp_path, lambda m: json.dumps({"compound_ref": "CPD-1", "yield_pct": None, "analytics": {}}))
    read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    user = prov.calls[0][-1]["content"]
    assert SYN1 in user and "yield_pct" in user


def test_llm_garbage_is_reported_and_record_survives(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("CPD-1", SYN1)])
    llm, _ = llm_with(tmp_path, lambda m: "not json at all")
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    assert [s.compound_ref for s in syn] == ["CPD-1"] and syn[0].yield_pct is None
    assert any(i.code == "llm_extraction_failed" and i.severity == "warning" for i in issues)


def test_yield_over_100_is_dropped_with_a_warning(tmp_path):
    f = tmp_path / "n.txt"
    make_txt(f, [("CPD-1", "Crude product 1.1 g (104%) used as is.")])
    llm, _ = llm_with(tmp_path, lambda m: json.dumps({"compound_ref": "CPD-1", "yield_pct": 104, "analytics": {}}))
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path, llm=llm)
    assert syn[0].yield_pct is None and any(i.code == "yield_out_of_range" for i in issues)


# ---------------------------------------------------------------- protocols
PROTO = ["Human recombinant enzyme (2 nM) was incubated with the compound for 15 min.",
         "IC50 values (nM) were obtained by nonlinear regression."]


@pytest.mark.parametrize("maker,ext", [(make_docx, "docx"), (make_txt, "txt")])
def test_protocol_file(tmp_path, maker, ext):
    f = tmp_path / f"enzymatic_assay.{ext}"
    maker(f, [("Enzymatic Assay", *PROTO)])
    llm, prov = llm_with(tmp_path, lambda m: json.dumps({"name": "Enzymatic Assay", "units": "nM"}))
    syn, prot, issues = read_text_file(f, kind="protocol", root=tmp_path, llm=llm)
    assert syn == [] and len(prot) == 1
    p = prot[0]
    assert (p.id, p.name, p.units) == ("enzymatic_assay", "Enzymatic Assay", "nM")
    assert PROTO[0] in p.text and p.source.file == f"enzymatic_assay.{ext}"


def test_protocol_units_not_in_text_are_dropped(tmp_path):
    f = tmp_path / "cell.txt"
    make_txt(f, [("Cell Proliferation Assay", "Cells were seeded in 384-well plates and treated for 7 days.")])
    llm, _ = llm_with(tmp_path, lambda m: json.dumps({"name": "Cell Proliferation Assay", "units": "uM"}))
    _, prot, issues = read_text_file(f, kind="protocol", root=tmp_path, llm=llm)
    assert prot[0].units is None and any(i.code == "units_not_verified" for i in issues)
    _, prot, _ = read_text_file(f, kind="protocol", root=tmp_path)  # no LLM
    assert prot[0].name == "Cell Proliferation Assay" and prot[0].units is None


# ---------------------------------------------------------------- routing
def test_classify_text():
    assert classify_text(SYN1 + SYN2) == "synthesis"
    assert classify_text(" ".join(PROTO) + " Cells were incubated in buffer, assay readout.") == "protocol"
    assert classify_text("Dear colleagues, lunch is at noon.") == "unknown"


def test_unknown_kind_is_a_warning(tmp_path):
    f = tmp_path / "memo.txt"
    f.write_text("Dear colleagues, lunch is at noon.\n", encoding="utf-8")
    syn, prot, issues = read_text_file(f, root=tmp_path)
    assert syn == [] and prot == [] and [i.code for i in issues] == ["text_kind_unknown"]


def test_docx_that_is_really_plain_text_is_still_read(tmp_path):
    # the organizers' "docx" files are plain UTF-8 text with a .docx extension
    f = tmp_path / "Записка.docx"
    f.write_text("Соединение 1\n\nПеремешивал 16 ч. Получил 82 мг, выход 53%.\n\nСоединение 2\n\nПолучил 30 мг, выход 39%.\n",
                 encoding="utf-8")
    syn, _, issues = read_text_file(f, kind="synthesis", root=tmp_path)
    assert [s.compound_ref for s in syn] == ["Соединение 1", "Соединение 2"]
    assert [(i.severity, i.code) for i in issues] == [("info", "docx_is_plain_text")]
