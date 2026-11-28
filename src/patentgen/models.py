"""Shared pydantic v2 data models. Every fact carries a Source (file + location)."""
from __future__ import annotations

from typing import Any, Literal

from pydantic import BaseModel, ConfigDict, Field, model_validator


class _Base(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class Source(_Base):
    """Where a fact came from: source file and location inside it (sheet/row, line, section)."""
    file: str
    location: str | None = None


class Compound(_Base):
    id: str  # internal stable id, independent of source codes and patent number
    smiles: str | None = None
    inchikey: str | None = None
    source_codes: list[str] = Field(default_factory=list)
    names: list[str] = Field(default_factory=list)
    patent_number: int | None = Field(default=None, ge=1)  # assigned only at final render


class SynthesisRecord(_Base):
    compound_id: str | None = None  # internal id; set by the registry (A3) after matching
    compound_ref: str | None = None  # compound code/name exactly as written in the source (set by ingest)
    text: str
    yield_pct: float | None = Field(default=None, ge=0, le=100)
    analytics: dict[str, Any] = Field(default_factory=dict)
    source: Source

    @model_validator(mode="after")
    def _has_compound_key(self) -> SynthesisRecord:
        if not (self.compound_id or self.compound_ref):
            raise ValueError("either compound_id or compound_ref is required")
        return self


class AssayProtocol(_Base):
    id: str
    name: str
    text: str
    units: str | None = None
    source: Source


class AssayResult(_Base):
    compound_id: str | None = None  # internal id; set by the registry (A3) after matching
    compound_ref: str | None = None  # compound code/name exactly as written in the source (set by ingest)
    assay_id: str
    value: float | None = None  # None = missing value (a warning is issued elsewhere)
    unit: str | None = None
    # '=', '<', '>' with `value`; 'range' = interval [value, value_max] (e.g. a class published as '50-1000')
    relation: Literal["=", "<", ">", "range"] = "="
    value_max: float | None = None  # upper end, only for relation='range'
    n_replicates: int | None = Field(default=None, ge=1)
    raw: str | None = None  # original cell text ('>10 uM', 'ND', '50-1000'), kept for traceability
    category: str | None = None  # activity category label assigned by binning (A4), never by an LLM
    source: Source

    @model_validator(mode="after")
    def _check_result(self) -> AssayResult:
        if not (self.compound_id or self.compound_ref):
            raise ValueError("either compound_id or compound_ref is required")
        if self.relation == "range":
            if self.value is None or self.value_max is None or self.value > self.value_max:
                raise ValueError("relation='range' needs value <= value_max")
        elif self.value_max is not None:
            raise ValueError("value_max is allowed only with relation='range'")
        return self


class ActivityBin(_Base):
    label: str  # e.g. 'A'
    min: float | None = None  # None = open lower end
    max: float | None = None  # None = open upper end
    unit: str = "nM"
    assay_id: str

    @model_validator(mode="after")
    def _check_range(self) -> ActivityBin:
        if self.min is not None and self.max is not None and self.min > self.max:
            raise ValueError("min must be <= max")
        return self


class SubstituentClass(_Base):
    """Named substituent class defined by a SMARTS pattern, e.g. 'C1-C6 alkyl'."""
    name: str
    smarts: str
    description: str | None = None


class Variable(_Base):
    """Markush variable (R1, X1, ...) with the substituent classes it may take."""
    name: str
    classes: list[str] = Field(default_factory=list)  # SubstituentClass names
    allowed_atoms: list[str] = Field(default_factory=list)  # for atom variables, e.g. ['N', 'CR1']
    description: str | None = None


class RingClosureRule(_Base):
    """Rule that two variables may be joined into a ring (e.g. 'R8 and R9 form 3-6 membered ring')."""
    variables: list[str]
    ring_sizes: list[int] = Field(default_factory=list)
    ring_types: list[str] = Field(default_factory=list)  # e.g. ['cycloalkyl', 'heterocycloalkyl']
    description: str | None = None


class MarkushSpec(_Base):
    core_smarts: str
    variables: list[Variable] = Field(default_factory=list)
    classes: list[SubstituentClass] = Field(default_factory=list)
    ring_closures: list[RingClosureRule] = Field(default_factory=list)


class MarkushVariant(_Base):
    name: str
    spec: MarkushSpec
    metrics: dict[str, float] = Field(default_factory=dict)  # coverage, precision, ...


class Claim(_Base):
    number: int = Field(ge=1)
    text: str
    depends_on: list[int] = Field(default_factory=list)

    @model_validator(mode="after")
    def _check_deps(self) -> Claim:
        if any(d >= self.number or d < 1 for d in self.depends_on):
            raise ValueError("a claim may depend only on earlier claims")
        return self


class CompoundLink(_Base):
    """Link of a source record's compound reference to an internal compound (A3 matching cascade)."""
    compound_ref: str
    compound_id: str | None = None
    method: Literal["code", "structure", "fuzzy", "manual", "none"]
    confidence: float = Field(ge=0, le=1)
    status: Literal["linked", "review"] = "linked"  # 'review' = in the manual review queue
    source: Source

    @model_validator(mode="after")
    def _linked_needs_id(self) -> CompoundLink:
        if self.status == "linked" and not self.compound_id:
            raise ValueError("a 'linked' link needs compound_id")
        return self


class ValidationIssue(_Base):
    severity: Literal["info", "warning", "error"]
    code: str
    message: str
    refs: list[str] = Field(default_factory=list)


class PatentDraft(_Base):
    title: str = ""
    compounds: list[Compound] = Field(default_factory=list)
    syntheses: list[SynthesisRecord] = Field(default_factory=list)
    protocols: list[AssayProtocol] = Field(default_factory=list)
    results: list[AssayResult] = Field(default_factory=list)
    links: list[CompoundLink] = Field(default_factory=list)
    activity_bins: list[ActivityBin] = Field(default_factory=list)
    markush: MarkushSpec | None = None
    variants: list[MarkushVariant] = Field(default_factory=list)
    claims: list[Claim] = Field(default_factory=list)
    sections: dict[str, str] = Field(default_factory=dict)  # SUMMARY, ... with {{cmpd:ID}} placeholders
    issues: list[ValidationIssue] = Field(default_factory=list)
