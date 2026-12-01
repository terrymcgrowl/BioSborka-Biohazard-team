"""Consistency validator (task A5): eight deterministic checks of a draft against its own data.

    run_all(draft, registry=None, sources=(), *, spec=None) -> list[ValidationIssue]
    to_markdown(issues) -> str   # report grouped by severity

Checks (issue codes in brackets; validators warn, they never raise):
 1. every compound is covered by the selected Markush spec          [V1_NOT_COVERED, V1_BAD_STRUCTURE]
 2. numbering 1..N without gaps/duplicates, no dangling references  [V2_UNNUMBERED, V2_DUPLICATE_NUMBER,
                                                                     V2_NUMBERING_GAP, V2_DANGLING_REF]
 3. every example has synthesis and assay data ('ND' counts as an explicit no-data flag)
                                                                    [V3_NO_SYNTHESIS, V3_NO_ASSAY]
 4. claims refer only to existing variables and compounds            [CLAIM_* from render.sections.check_claims]
 5. Markush definitions in DETAILED DESCRIPTION equal the spec       [V5_DEFINITION_MISSING, V5_DEFINITION_EXTRA]
 6. every number in generated text exists in the source data         [V6_NUMBER_NOT_IN_SOURCE]
 7. no leftover template placeholders                                [V7_PLACEHOLDER]
 8. no literature citations absent from the inputs                   [V8_CITATION_NOT_IN_INPUTS]
Checks 1, 4 (variables) and 5 need ``spec`` (a ``markush.core.MarkushSpec``); without it they are reported
as skipped (info ``V0_SKIPPED``). The draft text is expected *before* render, with ``{{cmpd:ID}}`` placeholders.
"""
from __future__ import annotations

import re
from typing import Any, Iterable, Sequence

from patentgen.models import PatentDraft, ValidationIssue

__all__ = ["run_all", "to_markdown", "KNOWN_PLACEHOLDERS"]

KNOWN_PLACEHOLDERS = frozenset({"cmpd", "structure", "formula", "group"})

_PH = re.compile(r"\{\{\s*([A-Za-z_]+)\s*:\s*([^{}]*?)\s*\}\}")
_ANY_BRACES = re.compile(r"\{\{[^{}]*\}\}|\{\{|\}\}|\{[A-Za-z_]+\}|\[(?:INSERT|TODO)[^\]]*\]|\b(?:TODO|TBD|XXX)\b")
# a number standing alone (not part of C1-6, R1, H2O, A1, 1H-pyrazole, ...)
_NUM = re.compile(r"(?<![\w.\-])\d+(?:\.\d+)?(?![\w])")
_CLAIM_REF = re.compile(r"\bclaims?\s+\d+(?:\s*(?:to|-|or|and|,)\s*\d+)*", re.I)
_CITATION = re.compile(
    r"[A-Z][A-Za-z\-]+\s+et\s+al\.?"
    r"|\b(?:WO|US|EP|CN|JP|KR)\s?\d{2,4}[/\s,]?\d{3,}(?:[,\s]?\d{3})*(?:\s?[A-Z]\d?)?"
    r"|\b(?:doi:\s*)?10\.\d{4,9}/\S+"
    r"|\bPMID:?\s*\d+"
    r"|\bJ\.\s?(?:Med|Org|Am)\.\s?Chem\.[^.;]*",
    re.I)
_DEF_LINE = re.compile(r"^(?:each\s+(?:of\s+)?)?[A-Z][a-z]?\d+\b.*\b(?:is|are)\b.*$", re.M)


def _issue(sev: str, code: str, msg: str, refs: Sequence[str] = ()) -> ValidationIssue:
    return ValidationIssue(severity=sev, code=code, message=msg, refs=list(refs))


def _texts(draft: PatentDraft) -> dict[str, str]:
    """Generated text by location: sections + each claim."""
    out = {k: v for k, v in draft.sections.items()}
    out.update({f"claim {c.number}": c.text for c in draft.claims})
    return out


# ------------------------------------------------------------------------------------------- 1
def check_coverage(draft: PatentDraft, spec: Any) -> list[ValidationIssue]:
    from rdkit import Chem
    from patentgen.markush import core as mk
    out = []
    for c in draft.compounds:
        mol = Chem.MolFromSmiles(c.smiles) if c.smiles else None
        if mol is None:
            out.append(_issue("warning", "V1_BAD_STRUCTURE", f"compound {c.id} has no readable structure", [c.id]))
            continue
        ok, reasons = mk.covers(spec, mol, ref=c.id)
        if not ok:
            out.append(_issue("error", "V1_NOT_COVERED",
                              f"compound {c.id} is not covered by the Markush formula: {'; '.join(reasons)}", [c.id]))
    return out


# ------------------------------------------------------------------------------------------- 2
def check_numbering(draft: PatentDraft) -> list[ValidationIssue]:
    out = []
    nums: dict[int, list[str]] = {}
    for c in draft.compounds:
        if c.patent_number is None:
            out.append(_issue("error", "V2_UNNUMBERED", f"compound {c.id} has no patent number", [c.id]))
        else:
            nums.setdefault(c.patent_number, []).append(c.id)
    for n, ids in sorted(nums.items()):
        if len(ids) > 1:
            out.append(_issue("error", "V2_DUPLICATE_NUMBER", f"number {n} is used by {', '.join(ids)}", ids))
    if nums:
        missing = sorted(set(range(1, max(nums) + 1)) - set(nums))
        if missing:
            out.append(_issue("error", "V2_NUMBERING_GAP",
                              f"numbering 1..{max(nums)} has gaps: {', '.join(map(str, missing))}",
                              [str(m) for m in missing]))
    known = {c.id for c in draft.compounds}
    for where, text in _texts(draft).items():
        for kind, val in _PH.findall(text):
            if kind in ("cmpd", "structure") and val not in known:
                out.append(_issue("error", "V2_DANGLING_REF", f"{where}: {{{{{kind}:{val}}}}} refers to no compound",
                                  [where, val]))
    return out


# ------------------------------------------------------------------------------------------- 3
def check_examples_data(draft: PatentDraft) -> list[ValidationIssue]:
    syn = {s.compound_id for s in draft.syntheses if s.compound_id}
    res = {r.compound_id for r in draft.results if r.compound_id}  # includes ND rows = explicit 'no data'
    out = []
    for c in draft.compounds:
        if c.id not in syn:
            out.append(_issue("warning", "V3_NO_SYNTHESIS", f"example {c.id} has no synthesis procedure", [c.id]))
        if c.id not in res:
            out.append(_issue("warning", "V3_NO_ASSAY",
                              f"example {c.id} has no assay result and no explicit 'ND' entry", [c.id]))
    return out


# ------------------------------------------------------------------------------------------- 4
def check_claim_refs(draft: PatentDraft, spec: Any | None) -> list[ValidationIssue]:
    known = {c.id for c in draft.compounds}
    if spec is not None:
        from patentgen.render.sections import check_claims
        return check_claims(draft.claims, spec, known)
    return [_issue("error", "CLAIM_UNKNOWN_COMPOUND", f"claim {c.number} refers to unknown compound {v}",
                   [str(c.number), v])
            for c in draft.claims for k, v in _PH.findall(c.text) if k == "cmpd" and v not in known]


# ------------------------------------------------------------------------------------------- 5
def check_definitions(draft: PatentDraft, spec: Any) -> list[ValidationIssue]:
    from patentgen.render.sections import variable_definitions
    dd = draft.sections.get("DETAILED DESCRIPTION")
    if dd is None:
        return [_issue("warning", "V5_DEFINITION_MISSING", "draft has no DETAILED DESCRIPTION section")]
    want = variable_definitions(spec)
    out = [_issue("error", "V5_DEFINITION_MISSING", f"DETAILED DESCRIPTION lacks the spec definition: '{d}'", [d])
           for d in want if d not in {ln.strip().rstrip(" ;.") for ln in dd.splitlines()}]
    for m in _DEF_LINE.finditer(dd):
        line = m.group(0).rstrip(" ;.")
        if line not in want:
            out.append(_issue("error", "V5_DEFINITION_EXTRA",
                              f"DETAILED DESCRIPTION defines a variable differently from the spec: '{line}'", [line]))
    return out


# ------------------------------------------------------------------------------------------- 6
def _numbers(text: str) -> set[float]:
    return {round(float(x), 6) for x in _NUM.findall(text)}


def _source_corpus(draft: PatentDraft, sources: Iterable[str]) -> str:
    parts = [s.text for s in draft.syntheses] + [p.text for p in draft.protocols] + list(sources)
    parts += [str(s.analytics) for s in draft.syntheses]
    parts += [f"{r.value} {r.value_max} {r.raw or ''}" for r in draft.results]
    parts += [f"{b.min} {b.max}" for b in draft.activity_bins]
    return "\n".join(parts)


def check_numbers(draft: PatentDraft, sources: Iterable[str], spec: Any | None = None) -> list[ValidationIssue]:
    allowed = _numbers(_source_corpus(draft, sources))
    if spec is not None:  # ring sizes etc. of the definitions come from the spec, not from sources
        from patentgen.render.sections import variable_definitions
        allowed |= _numbers("\n".join(variable_definitions(spec)))
    out = []
    for where, text in _texts(draft).items():
        body = _CLAIM_REF.sub(" ", _PH.sub(" ", text))
        body = re.sub(r"(?m)^(?:##.*|\d+\.\s|Table \d+\.?)", " ", body)  # headings, claim numbers, table numbers
        bad = sorted(n for n in _numbers(body) - allowed)
        if bad:
            shown = ", ".join(f"{n:g}" for n in bad[:10]) + (" ..." if len(bad) > 10 else "")
            out.append(_issue("warning", "V6_NUMBER_NOT_IN_SOURCE",
                              f"{where}: numbers not found in the source data: {shown}", [where]))
    return out


# ------------------------------------------------------------------------------------------- 7
def check_placeholders(draft: PatentDraft) -> list[ValidationIssue]:
    out = []
    for where, text in _texts(draft).items():
        for m in _ANY_BRACES.finditer(text):
            ph = _PH.fullmatch(m.group(0))
            if ph and ph.group(1) in KNOWN_PLACEHOLDERS and ph.group(2):
                continue
            out.append(_issue("error", "V7_PLACEHOLDER", f"{where}: leftover placeholder '{m.group(0)}'",
                              [where, m.group(0)]))
    return out


# ------------------------------------------------------------------------------------------- 8
def _norm(s: str) -> str:
    return re.sub(r"[\s.,:;/]", "", s).lower()


def check_citations(draft: PatentDraft, sources: Iterable[str]) -> list[ValidationIssue]:
    corpus = _norm(_source_corpus(draft, sources))
    out = []
    for where, text in _texts(draft).items():
        for m in _CITATION.finditer(_PH.sub(" ", text)):
            cit = m.group(0).strip()
            if _norm(cit) not in corpus:
                out.append(_issue("error", "V8_CITATION_NOT_IN_INPUTS",
                                  f"{where}: citation '{cit}' does not occur in the inputs", [where, cit]))
    return out


# ------------------------------------------------------------------------------------------- all
def run_all(draft: PatentDraft, registry: Any = None, sources: Iterable[str] = (), *,
            spec: Any | None = None) -> list[ValidationIssue]:
    """Run the eight checks. ``registry`` (A3) supplies compounds when the draft has none; ``sources`` are extra
    raw input texts (for checks 6 and 8) besides the synthesis/protocol texts and results held in the draft."""
    if not draft.compounds and registry is not None:
        draft = draft.model_copy(update={"compounds": list(registry.compounds)})
    sources = list(sources)
    issues: list[ValidationIssue] = []
    if spec is not None:
        issues += check_coverage(draft, spec) + check_definitions(draft, spec)
    else:
        issues.append(_issue("info", "V0_SKIPPED", "no Markush spec given: checks 1 and 5 skipped"))
    issues += check_numbering(draft)
    issues += check_examples_data(draft)
    issues += check_claim_refs(draft, spec)
    issues += check_numbers(draft, sources, spec)
    issues += check_placeholders(draft)
    issues += check_citations(draft, sources)
    return issues


def to_markdown(issues: Sequence[ValidationIssue], title: str = "Validation report") -> str:
    lines = [f"# {title}", ""]
    counts = {s: sum(i.severity == s for i in issues) for s in ("error", "warning", "info")}
    lines += [f"Issues: {len(issues)} (error {counts['error']}, warning {counts['warning']}, info {counts['info']}).", ""]
    for sev in ("error", "warning", "info"):
        group = [i for i in issues if i.severity == sev]
        if group:
            lines += [f"## {sev}", ""] + [f"- `{i.code}` {i.message}" for i in group] + [""]
    if not issues:
        lines.append("No issues found.")
    return "\n".join(lines).rstrip() + "\n"
