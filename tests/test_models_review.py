"""Review patch (A): ingest-stage records, interval results, compound links."""
import pytest
from pydantic import ValidationError

from patentgen.models import AssayResult, CompoundLink, PatentDraft, Source, SynthesisRecord

SRC = Source(file="notes.docx", location="para 4")


def test_records_may_carry_only_the_raw_compound_ref():
    s = SynthesisRecord(compound_ref="CPD-012", text="t", source=SRC)
    assert s.compound_id is None and s.compound_ref == "CPD-012"
    r = AssayResult(compound_ref="cmpd 12", assay_id="usp1", value=50, relation=">", source=SRC)
    assert r.compound_id is None


def test_record_without_any_compound_key_rejected():
    with pytest.raises(ValidationError):
        SynthesisRecord(text="t", source=SRC)
    with pytest.raises(ValidationError):
        AssayResult(assay_id="usp1", source=SRC)


def test_class_published_as_interval():
    r = AssayResult(compound_ref="1", assay_id="usp1", relation="range", value=50, value_max=1000,
                    unit="nM", raw="50-1000", category="B", source=SRC)
    assert (r.value, r.value_max, r.category) == (50, 1000, "B")


@pytest.mark.parametrize("kw", [
    dict(relation="range", value=50),                          # no upper end
    dict(relation="range", value=1000, value_max=50),          # reversed
    dict(relation="<", value=50, value_max=100),               # value_max only with range
])
def test_bad_interval_rejected(kw):
    with pytest.raises(ValidationError):
        AssayResult(compound_ref="1", assay_id="a", source=SRC, **kw)


def test_not_detected_keeps_raw_text():
    r = AssayResult(compound_ref="7", assay_id="a", value=None, raw="ND", source=SRC)
    assert r.value is None and r.raw == "ND"


def test_compound_link_linked_vs_review():
    CompoundLink(compound_ref="CPD-012", compound_id="c12", method="code", confidence=1.0, source=SRC)
    CompoundLink(compound_ref="cpd12?", method="fuzzy", confidence=0.6, status="review", source=SRC)
    with pytest.raises(ValidationError):
        CompoundLink(compound_ref="x", method="code", confidence=1.0, source=SRC)  # linked without id
    with pytest.raises(ValidationError):
        CompoundLink(compound_ref="x", compound_id="c", method="code", confidence=1.2, source=SRC)


def test_draft_with_links_roundtrip():
    d = PatentDraft(links=[CompoundLink(compound_ref="a", compound_id="c1", method="code", confidence=1, source=SRC)])
    assert PatentDraft.model_validate_json(d.model_dump_json()) == d
