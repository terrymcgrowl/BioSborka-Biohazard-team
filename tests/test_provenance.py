"""K6a: traceability rows, appendix table and Word comments on activity values."""
from docx import Document

from patentgen.models import AssayProtocol, AssayResult, Compound, PatentDraft, Source, SynthesisRecord
from patentgen.render.docx_export import export_docx
from patentgen.render.provenance import add_traceability, trace_rows


class Reg:
    numbering = {"c1": 1, "c2": 2}

    def code_to_number(self):
        return {}


def _draft() -> PatentDraft:
    return PatentDraft(
        compounds=[Compound(id="c1", smiles="CCO"), Compound(id="c2", smiles="CCN")],
        syntheses=[SynthesisRecord(compound_id="c1", text="Made.", yield_pct=45.0, analytics={"mh": [47.1]},
                                   source=Source(file="syn.txt", location="Example 1"))],
        results=[AssayResult(compound_id="c1", assay_id="usp1", value=23.0, unit="nM", category="A",
                             source=Source(file="act.xlsx", location="Sheet1!B2")),
                 AssayResult(compound_id="c2", assay_id="usp1", value=None, raw="ND",
                             source=Source(file="act.xlsx", location="Sheet1!B3"))],
        protocols=[AssayProtocol(id="a1", name="USP1 assay", text="...", source=Source(file="bio.txt"))])


def test_every_value_has_a_source():
    rows = trace_rows(_draft())
    st = [r.statement for r in rows]
    assert "yield 45%" in st and "[M+H]+ found 47.1" in st and "usp1: 23 nM (category A)" in st and "usp1: ND" in st
    assert all(r.source.file for r in rows)


def test_docx_appendix_and_comments(tmp_path):
    d = _draft()
    p = add_traceability(export_docx(d, Reg(), tmp_path / "d.docx"), d, Reg())
    doc = Document(str(p))
    assert "Traceability appendix" in [x.text for x in doc.paragraphs]
    last = doc.tables[-1]
    assert [c.text for c in last.rows[0].cells] == ["Compound No.", "Statement", "Source"]
    assert ["1", "usp1: 23 nM (category A)", "act.xlsx, Sheet1!B2"] in [[c.text for c in r.cells] for r in last.rows]
    assert [c.text for c in doc.comments] == ["Source: act.xlsx, Sheet1!B2", "Source: act.xlsx, Sheet1!B3"]
