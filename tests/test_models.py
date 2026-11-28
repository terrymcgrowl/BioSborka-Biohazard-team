"""Tests for patentgen.models."""
import pytest
from pydantic import ValidationError

from patentgen.models import (ActivityBin, AssayResult, Claim, Compound, MarkushSpec, MarkushVariant,
                              PatentDraft, Source, SynthesisRecord, ValidationIssue)

SRC = Source(file="a.txt", location="line 3")


def test_compound_defaults_and_patent_number():
    c = Compound(id="c1")
    assert c.smiles is None and c.source_codes == [] and c.patent_number is None
    with pytest.raises(ValidationError):
        Compound(id="c1", patent_number=0)


def test_extra_fields_rejected():
    with pytest.raises(ValidationError):
        Compound(id="c1", bogus=1)


def test_synthesis_yield_range_and_source_required():
    SynthesisRecord(compound_id="c1", text="t", yield_pct=53.0, source=SRC)
    with pytest.raises(ValidationError):
        SynthesisRecord(compound_id="c1", text="t", yield_pct=101, source=SRC)
    with pytest.raises(ValidationError):
        SynthesisRecord(compound_id="c1", text="t")


def test_assay_result_relation_and_missing_value():
    r = AssayResult(compound_id="c1", assay_id="usp1", relation="<", source=SRC)
    assert r.value is None and r.relation == "<"
    with pytest.raises(ValidationError):
        AssayResult(compound_id="c1", assay_id="usp1", relation=">=", source=SRC)
    with pytest.raises(ValidationError):
        AssayResult(compound_id="c1", assay_id="usp1", n_replicates=0, source=SRC)


def test_activity_bin_open_ends_and_bad_range():
    assert ActivityBin(label="A", max=50, assay_id="usp1").min is None
    with pytest.raises(ValidationError):
        ActivityBin(label="B", min=100, max=50, assay_id="usp1")


def test_claim_dependencies():
    Claim(number=2, text="x", depends_on=[1])
    with pytest.raises(ValidationError):
        Claim(number=2, text="x", depends_on=[2])
    with pytest.raises(ValidationError):
        Claim(number=0, text="x")


def test_issue_severity():
    ValidationIssue(severity="warning", code="W1", message="m")
    with pytest.raises(ValidationError):
        ValidationIssue(severity="fatal", code="W1", message="m")


def test_patent_draft_roundtrip():
    d = PatentDraft(compounds=[Compound(id="c1", names=["x"])],
                    variants=[MarkushVariant(name="v", spec=MarkushSpec(core_smarts="c1ccccc1"),
                                             metrics={"coverage": 1.0})],
                    claims=[Claim(number=1, text="A compound")])
    assert PatentDraft.model_validate_json(d.model_dump_json()) == d
