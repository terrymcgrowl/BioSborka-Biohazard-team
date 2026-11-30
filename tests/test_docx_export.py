from docx import Document
from patentgen.models import (Claim, Compound, PatentDraft, Source, ValidationIssue)
from patentgen.registry.core import Registry
from patentgen.render.docx_export import export_docx


class DummyRegistry:
    numbering = {"c1": 1, "c2": 2}
    def code_to_number(self):
        return {"OLD-1": 1}


def test_docx_sections_claim_numbers_and_structure_count(tmp_path):
    draft = PatentDraft(
        title="Example invention",
        compounds=[Compound(id="c1", smiles="CCO"), Compound(id="c2", smiles="c1ccccc1")],
        sections={"SUMMARY": "Summary text {{cmpd:c1}}.",
                  "DETAILED DESCRIPTION": "R1 may be C1-6 alkyl.",
                  "EXAMPLES": "Example details.", "CLAIMS": "Claim section"},
        claims=[Claim(number=1, text="A compound {{cmpd:c1}}."), Claim(number=2, text="The compound of claim 1.")],
        issues=[ValidationIssue(severity="warning", code="WARN", message="review me")],
    )
    path = export_docx(draft, DummyRegistry(), tmp_path / "draft.docx", include_review_notes=True)
    reopened = Document(path)
    text = "\n".join(p.text for p in reopened.paragraphs)
    headings = [p.text for p in reopened.paragraphs if p.style.name.startswith("Heading")]
    assert headings.index("Summary") < headings.index("Detailed Description") < headings.index("Examples") < headings.index("Claims") < headings.index("Review notes")
    assert "Summary text 1." in text
    assert "Review notes" in text and "WARN" in text
    claims = [p.text for p in reopened.paragraphs if p.text.startswith(("1. ", "2. "))]
    assert claims == ["1. A compound 1.", "2. The compound of claim 1."]
    images = sum(1 for rel in reopened.part.rels.values() if rel.reltype.endswith("/image"))
    assert images == len(draft.compounds)
    assert "Table of Contents" in headings
