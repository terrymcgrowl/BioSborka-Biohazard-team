"""Patent text sections (task B3): SUMMARY, DETAILED DESCRIPTION, EXAMPLES and CLAIMS in English.

Every fact in the output comes from structured data (a :class:`~patentgen.markush.core.MarkushSpec`,
registry compounds, synthesis records, assay protocols, binned activity) and from fixed templates.
Structures, formulas, Markush coverage and activity categories are computed by code (RDKit), never by
an LLM. The only LLM use is *optional polishing of connecting prose* (:func:`polish_paragraph`): the
model gets a single templated sentence, may only reword it, and the answer is rejected (falling back
to the template text) unless all numbers, placeholders and technical tokens are unchanged
(:func:`check_preserved`). Claims, variable definitions, procedures, tables and legends are never sent
to an LLM.

Placeholders (all of the form ``{{kind:value}}``; numbers are substituted only at final render):

* ``{{cmpd:ID}}``      patent number of the compound with internal id ``ID``;
* ``{{structure:ID}}`` drawing of compound ``ID`` (own line);
* ``{{formula:I}}``    drawing of the Markush formula (own line);
* ``{{group:SMILES}}`` drawing of a substituent group given as SMILES with ``*`` = attachment point.

Plain-text conventions of the section text: a line starting with ``## `` is a heading; lines starting
with ``|`` form a pipe table; paragraphs are separated by one empty line.
"""
from __future__ import annotations

import re
from collections import Counter
from dataclasses import dataclass, field
from typing import Any, Mapping, Sequence

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

from patentgen import llm
from patentgen.markush import core as mk
from patentgen.markush.variants import class_subsumes
from patentgen.models import (
    ActivityBin,
    AssayProtocol,
    AssayResult,
    Claim,
    Compound,
    PatentDraft,
    Source,
    SynthesisRecord,
    ValidationIssue,
)

__all__ = [
    "ACTIVITY_TABLE_NUMBER",
    "ISSUE_CODES",
    "POLISH_SYSTEM",
    "AssayInfo",
    "ActivityCell",
    "UseSpec",
    "Narrowing",
    "SectionContext",
    "SectionResult",
    "ClaimsResult",
    "SectionsBundle",
    "ExampleEntry",
    "ExampleBlock",
    "PolishOutcome",
    "join_list",
    "class_phrase",
    "variable_definitions",
    "format_legend",
    "narrowings_from_spec",
    "activity_from_results",
    "activity_from_binning",
    "check_preserved",
    "polish_paragraph",
    "check_claims",
    "build_example_blocks",
    "summary",
    "detailed_description",
    "examples",
    "claims",
    "build_sections",
    "store_in_draft",
]

#: number of the activity table in the Examples (referenced from the detailed description)
ACTIVITY_TABLE_NUMBER = 1
#: proton mass used for the calculated [M+H]+ of the MH check
PROTON_MASS = 1.007276
#: max |found - calculated| of [M+H]+ before MH_MISMATCH is reported (low-resolution LC-MS)
MH_TOLERANCE = 0.5

ISSUE_CODES = frozenset({
    "VARIABLE_UNDEFINED", "NARROWING_UNKNOWN_VARIABLE", "NARROWING_EMPTY", "NARROWING_NOT_WITHIN_PARENT",
    "NARROWING_BAD_PARENT", "NARROWING_PARENT_REJECTED", "COMPOUND_NOT_COVERED", "COVERAGE_UNKNOWN",
    "COMPOUND_BAD_SMILES", "USE_NOT_SPECIFIED", "CLAIM_BAD_DEPENDENCY", "CLAIM_UNKNOWN_VARIABLE",
    "CLAIM_UNKNOWN_COMPOUND", "CLAIM1_VARIABLE_MISSING", "RESULT_NOT_LINKED", "ACTIVITY_CONFLICT",
    "ACTIVITY_UNCLASSIFIED", "ACTIVITY_MISSING", "ACTIVITY_COMPOUND_UNKNOWN", "NO_BINS", "NO_SYNTHESIS",
    "NO_STRUCTURE", "SYNTHESIS_COMPOUND_UNKNOWN", "PROCEDURE_NOT_ENGLISH", "MH_MISMATCH",
    "ANALYTICS_UNRENDERABLE", "ASSAY_PROTOCOL_MISSING", "POLISH_REJECTED", "POLISH_FAILED",
})

POLISH_SYSTEM = (
    "You are a copy editor for patent applications. You may only improve the wording and flow of the "
    "single paragraph you are given. You must NOT add, remove or change any facts, chemical structures, "
    "compound names, numbers, units, claim references, formula labels, variable names or placeholders. "
    "Every placeholder written as {{kind:value}} must stay exactly as given, character for character. "
    "Do not add citations, references, examples, advantages or explanations. "
    "Answer with the revised paragraph only: no comments, no quotes, no markdown."
)
_POLISH_PROMPT = (
    "Rewrite the following paragraph of a patent application in clear, formal patent English. "
    "Keep all numbers, placeholders in double curly braces, technical terms and the meaning exactly as "
    "given. Return only the rewritten paragraph.\n\nTEXT:\n"
)

_PLACEHOLDER = re.compile(r"\{\{[a-z]+:[^{}]+\}\}")
_CMPD = re.compile(r"\{\{cmpd:([^{}]+)\}\}")
_FORMULA = re.compile(r"Formula\s*\(([^)]*)\)")
_CATEGORY = re.compile(r"\bcategor(?:y|ies)\s+([A-Z])\b")
_VAR_TOKEN = re.compile(r"\b[A-Z][A-Za-z]?\d+\b")
_TOKEN = re.compile(r"[A-Za-z0-9](?:[A-Za-z0-9/+\-.,]*[A-Za-z0-9])?")
_CITATION = re.compile(r"\bet\s+al\b|\bdoi\b|https?://|\bref\.", re.I)
_CYRILLIC = re.compile(r"[\u0400-\u04FF]")
_UNIT_FACTORS = {"pM": 1e-3, "nM": 1.0, "uM": 1e3, "\u00b5M": 1e3, "\u03bcM": 1e3, "mM": 1e6}
#: measures for which a LOWER value means a stronger effect (only these get a 'most potent category' sentence)
_LOWER_IS_BETTER = frozenset({"IC50", "EC50", "KI", "KD", "GI50", "CC50"})
_ANALYTICS_LABELS = {
    "nmr": "NMR", "1h_nmr": "1H NMR", "h_nmr": "1H NMR", "13c_nmr": "13C NMR", "lcms": "LC-MS", "ms": "MS",
    "hplc": "HPLC", "mp": "Melting point", "rt": "Retention time",
}
# the key of an analytics field comes from the source file, so it keeps the source language
_LABEL_WORDS = {"ямр": "NMR", "янр": "NMR", "лкмс": "LC-MS", "лхмс": "LC-MS", "масс": "MS", "хплх": "HPLC",
                "тпл": "Melting point", "вэжх": "HPLC", "мгц": "MHz", "ггц": "GHz"}
_SKIP_ANALYTICS = frozenset({"mh", "block_kind"})


# =============================================================================== data classes
@dataclass
class AssayInfo:
    """Display data of an assay: ``id`` is the ``assay_id`` of results and bins, ``protocol_id`` links it to an
    :class:`~patentgen.models.AssayProtocol`, ``measure`` is the quantity of the legend (IC50, EC50, ...)."""

    id: str
    label: str
    measure: str = "IC50"
    protocol_id: str | None = None


@dataclass
class ActivityCell:
    """One cell of the activity table: category label (None = no category) and the sources of its data."""

    category: str | None
    sources: list[Source] = field(default_factory=list)


@dataclass
class UseSpec:
    """Target and disease of the method-of-use claims, supplied by the user (never guessed from the data)."""

    target: str | None = None
    disease: str | None = None


@dataclass
class Narrowing:
    """A dependent claim that restricts the listed variables to the given classes. ``depends_on`` is the
    intended claim number of the parent: 1 = the Markush claim (default), ``i + 2`` = ``narrowings[i]``."""

    restrictions: dict[str, list[mk.SubstituentClass]]
    depends_on: int | None = None


@dataclass
class SectionContext:
    """Everything the sections are written from. Nothing in it is modified by this module."""

    spec: mk.MarkushSpec
    compounds: list[Compound]
    syntheses: list[SynthesisRecord] = field(default_factory=list)
    protocols: list[AssayProtocol] = field(default_factory=list)
    assays: list[AssayInfo] = field(default_factory=list)
    bins: list[ActivityBin] = field(default_factory=list)
    activity: dict[tuple[str, str], ActivityCell] = field(default_factory=dict)  # (compound id, assay id)
    use: UseSpec = field(default_factory=UseSpec)
    narrowings: list[Narrowing] = field(default_factory=list)
    formula_label: str = "I"
    check_coverage: bool = True
    include_intermediates: bool = True
    include_formula_line: bool = True


@dataclass
class SectionResult:
    """Text of one section + issues + the sources of the facts used + polishing statistics."""

    text: str
    issues: list[ValidationIssue] = field(default_factory=list)
    sources: list[Source] = field(default_factory=list)
    polished: int = 0  # paragraphs replaced by the LLM version
    rejected: int = 0  # paragraphs where the LLM answer failed the check (template text kept)


@dataclass
class ClaimsResult:
    claims: list[Claim]
    text: str
    issues: list[ValidationIssue] = field(default_factory=list)


@dataclass
class SectionsBundle:
    summary: SectionResult
    detailed_description: SectionResult
    examples: SectionResult
    claims: ClaimsResult
    technical_field: str = ""
    abstract: str = ""

    @property
    def sections(self) -> dict[str, str]:
        out = {"SUMMARY": self.summary.text, "DETAILED DESCRIPTION": self.detailed_description.text,
               "EXAMPLES": self.examples.text}
        if self.technical_field:
            out["TECHNICAL FIELD"] = self.technical_field
        if self.abstract:
            out["ABSTRACT"] = self.abstract
        return out

    @property
    def issues(self) -> list[ValidationIssue]:
        """All issues of the four parts, duplicates removed (the same problem is seen by several sections)."""
        return _dedupe([*self.summary.issues, *self.detailed_description.issues, *self.examples.issues,
                        *self.claims.issues])


@dataclass
class ExampleEntry:
    """One synthesis record rendered: procedure text, yield and analytics lines (all verbatim from the source)."""

    procedure: str
    yield_pct: float | None
    lines: list[str]
    source: Source


@dataclass
class ExampleBlock:
    """One Examples block: a compound (``compound_id`` set) or an intermediate (``compound_id`` None)."""

    heading: str
    compound_id: str | None
    name: str | None
    formula: str | None
    calc_mh: float | None
    entries: list[ExampleEntry]

    @property
    def sources(self) -> list[Source]:
        return [e.source for e in self.entries]


@dataclass
class PolishOutcome:
    text: str  # polished text when ``used`` else the original
    used: bool
    problems: list[str] = field(default_factory=list)
    failed: bool = False  # the LLM call itself failed


@dataclass
class _Para:
    text: str
    polish: bool = False


@dataclass
class _Accepted:
    number: int
    parent: int
    narrowing: Narrowing


# =============================================================================== small helpers
def ph(kind: str, value: str) -> str:
    """Placeholder ``{{kind:value}}``."""
    return "{{" + f"{kind}:{value}" + "}}"


def _issue(sev: str, code: str, msg: str, refs: Sequence[str] = ()) -> ValidationIssue:
    return ValidationIssue(severity=sev, code=code, message=msg, refs=list(refs))  # type: ignore[arg-type]


def _dedupe(issues: Sequence[ValidationIssue]) -> list[ValidationIssue]:
    seen: list[ValidationIssue] = []
    for i in issues:
        if i not in seen:
            seen.append(i)
    return seen


def _unique_sources(sources: Sequence[Source]) -> list[Source]:
    out: dict[tuple[str, str | None], Source] = {}
    for s in sources:
        out.setdefault((s.file, s.location), s)
    return list(out.values())


def join_list(items: Sequence[str], conj: str = "and") -> str:
    """'a', 'a and b', 'a, b, and c' (serial comma)."""
    items = list(items)
    if not items:
        return ""
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} {conj} {items[1]}"
    return ", ".join(items[:-1]) + f", {conj} {items[-1]}"


def _ordered_compounds(ctx: SectionContext) -> list[Compound]:
    cs = list(ctx.compounds)
    if cs and all(c.patent_number is not None for c in cs):
        cs.sort(key=lambda c: c.patent_number or 0)
    return cs


def _num(x: float) -> str:
    return str(int(x)) if float(x).is_integer() else f"{x:g}"


def _display_name(c: Compound) -> str | None:
    codes = {s.casefold() for s in c.source_codes}
    for n in c.names:
        if n.casefold() not in codes and "{" not in n and "}" not in n and n.strip():
            return n.strip()
    return None


def _para_join(paras: Sequence[_Para]) -> list[_Para]:
    return [p for p in paras if p.text.strip()]


# =============================================================================== class and definition text
def _group_smiles(smarts: str) -> str:
    text = smarts.replace("[#0]", "*").replace("[*]", "*")
    mol = Chem.MolFromSmiles(text)
    out = Chem.MolToSmiles(mol) if mol is not None else text
    return out.replace("{", "").replace("}", "")


def _atom_symbol(cls: mk.SubstituentClass) -> str | None:
    if not cls.smarts:
        return None
    q = Chem.MolFromSmarts(cls.smarts)
    if q is None or q.GetNumAtoms() != 1:
        return None
    z = q.GetAtomWithIdx(0).GetAtomicNum()
    return Chem.GetPeriodicTable().GetElementSymbol(z) if z > 0 else None


def class_phrase(cls: mk.SubstituentClass, kind: str = "substituent") -> str:
    """Patent-style phrase of one substituent class: ``'C1-6 alkyl'``, ``'optionally substituted C1-6 alkyl'``,
    ``'{{group:*C1CC1}}'`` for an exact group, the element symbol (``'N'``) for an atom variable."""
    if kind == "atom":
        symbol = _atom_symbol(cls)
        if symbol:
            return symbol
    if cls.type in ("literal", "other"):
        return ph("group", _group_smiles(cls.smarts)) if cls.smarts else "a specific group"
    label = cls.label
    suffix = ", optionally substituted"
    if label.endswith(suffix):
        return "optionally substituted " + label[: -len(suffix)]
    return label


def _ring_phrase(sizes: Sequence[int]) -> str:
    sizes = sorted(set(sizes))
    if not sizes:
        return "a ring"
    if len(sizes) == 1:
        return f"a {sizes[0]}-membered ring"
    if len(sizes) == 2:
        return f"a {sizes[0]}- or {sizes[1]}-membered ring"
    return "a " + ", ".join(f"{s}-" for s in sizes[:-1]) + f", or {sizes[-1]}-membered ring"


def _definition_line(names: Sequence[str], kind: str, phrases: Sequence[str]) -> str:
    many = len(names) > 1
    if kind == "atom":
        subject = f"each of {join_list(names)}" if many else names[0]
        return f"{subject} is {join_list(phrases, 'or')}"
    if len(phrases) == 1:
        subject = f"each of {join_list(names)}" if many else names[0]
        return f"{subject} is {phrases[0]}"
    subject = f"each of {join_list(names)}" if many else f"each {names[0]}"
    return f"{subject} is independently selected from {join_list(phrases)}"


def variable_definitions(
    spec: mk.MarkushSpec, restrictions: Mapping[str, Sequence[mk.SubstituentClass]] | None = None
) -> list[str]:
    """Definition lines of the Markush variables, e.g. ``'each R1 is independently selected from hydrogen, halo,
    and C1-6 alkyl'``. Variables with identical class lists are merged (``'each of R1 and R3 is ...'``);
    ring closures follow as extra lines. ``restrictions`` replaces the classes of the named variables.
    Variables without classes are skipped (reported by :func:`claims` as VARIABLE_UNDEFINED)."""
    groups: dict[tuple[str, tuple[str, ...]], list[str]] = {}
    extra: list[str] = []
    for name, var in spec.variables.items():
        classes = list(restrictions[name]) if restrictions and name in restrictions else list(var.allowed)
        if not classes:
            if var.kind == "index" and var.description:
                extra.append(f"{name} is {var.description}")
            continue
        phrases = tuple(class_phrase(c, var.kind) for c in classes)
        groups.setdefault((var.kind, phrases), []).append(name)
    lines = [_definition_line(names, kind, phrases) for (kind, phrases), names in groups.items()]
    lines += extra
    for clo in spec.closures:
        lines.append(f"{join_list(clo.variables)} may be taken together with the atoms to which they are "
                     f"attached to form {_ring_phrase(clo.ring_sizes)}")
    return lines


def _definition_issues(spec: mk.MarkushSpec) -> list[ValidationIssue]:
    out = []
    for name, var in spec.variables.items():
        if not var.allowed and not (var.kind == "index" and var.description):
            out.append(_issue("error", "VARIABLE_UNDEFINED",
                              f"variable {name} has no allowed classes; its definition is omitted", [name]))
    return out


def _definition_block(spec: mk.MarkushSpec) -> str:
    lines = variable_definitions(spec)
    return "wherein:\n" + ";\n".join(lines) + "." if lines else "wherein:"


# =============================================================================== narrowing (dependent claims)
#: class types whose carbon-count range carries no meaning (their label shows no size)
_NO_SIZE_TYPES = frozenset({"hydrogen", "halo", "hydroxy", "oxo", "thioxo", "cyano", "nitro"})


def _class_within(inner: mk.SubstituentClass, outers: Sequence[mk.SubstituentClass]) -> bool:
    """Is every group of ``inner`` allowed by one of ``outers``? Equal classes count; classes of a size-less type
    (halo, hydrogen, ...) match by type; the rest is decided by ``variants.class_subsumes`` (conservative)."""
    if inner in outers:
        return True
    if inner.type in _NO_SIZE_TYPES:
        return any(o.type == inner.type for o in outers)
    return any(class_subsumes(o, inner) for o in outers)


def narrowings_from_spec(base: mk.MarkushSpec, narrow: mk.MarkushSpec) -> tuple[list[Narrowing], list[ValidationIssue]]:
    """One :class:`Narrowing` per variable whose class list in ``narrow`` differs from ``base`` (typically
    ``base`` = medium/broad variant and ``narrow`` = narrow variant of ``markush.variants``). Whether each
    narrowing really lies inside its parent is checked by :func:`claims`."""
    out: list[Narrowing] = []
    issues: list[ValidationIssue] = []
    for name, nvar in narrow.variables.items():
        bvar = base.variables.get(name)
        if bvar is None:
            issues.append(_issue("warning", "NARROWING_UNKNOWN_VARIABLE",
                                 f"variable {name} of the narrow spec is not in the base spec", [name]))
        elif nvar.allowed != bvar.allowed:
            out.append(Narrowing(restrictions={name: list(nvar.allowed)}))
    return out, issues


def _accepted_narrowings(ctx: SectionContext) -> tuple[list[_Accepted], list[ValidationIssue]]:
    """Validate the narrowings: only variables of the spec, every class inside the parent's classes."""
    issues: list[ValidationIssue] = []
    effective: dict[int, dict[str, list[mk.SubstituentClass]]] = {
        1: {n: list(v.allowed) for n, v in ctx.spec.variables.items()}}
    actual: dict[int, int] = {1: 1}
    rejected: set[int] = set()
    out: list[_Accepted] = []
    for i, nar in enumerate(ctx.narrowings):
        intended = i + 2
        parent = nar.depends_on or 1
        if parent in rejected:
            issues.append(_issue("warning", "NARROWING_PARENT_REJECTED",
                                 f"narrowing {intended} depends on rejected narrowing {parent}", [str(intended)]))
            rejected.add(intended)
            continue
        if parent not in effective:
            issues.append(_issue("warning", "NARROWING_BAD_PARENT",
                                 f"narrowing {intended} depends on unknown claim {parent}", [str(intended)]))
            rejected.add(intended)
            continue
        ok = bool(nar.restrictions)
        if not nar.restrictions:
            issues.append(_issue("warning", "NARROWING_EMPTY", f"narrowing {intended} restricts nothing", [str(intended)]))
        for var, classes in nar.restrictions.items():
            if var not in ctx.spec.variables:
                issues.append(_issue("warning", "NARROWING_UNKNOWN_VARIABLE",
                                     f"narrowing {intended}: variable {var} is not in the Markush spec", [var]))
                ok = False
            elif not classes:
                issues.append(_issue("warning", "NARROWING_EMPTY",
                                     f"narrowing {intended}: no classes given for {var}", [var]))
                ok = False
            else:
                bad = [c for c in classes if not _class_within(c, effective[parent][var])]
                if bad:
                    issues.append(_issue("warning", "NARROWING_NOT_WITHIN_PARENT",
                                         f"narrowing {intended}: {', '.join(class_phrase(c) for c in bad)} for {var} "
                                         f"is not inside the classes of claim {parent}; the claim is not written", [var]))
                    ok = False
        if not ok:
            rejected.add(intended)
            continue
        number = len(out) + 2
        eff = dict(effective[parent])
        eff.update({k: list(v) for k, v in nar.restrictions.items()})
        effective[intended] = eff
        actual[intended] = number
        out.append(_Accepted(number=number, parent=actual[parent], narrowing=nar))
    return out, issues


def _clause(name: str, classes: Sequence[mk.SubstituentClass], kind: str) -> str:
    phrases = [class_phrase(c, kind) for c in classes]
    if len(phrases) == 1:
        return f"{name} is {phrases[0]}"
    if kind == "atom" or len(phrases) == 2:
        return f"{name} is {join_list(phrases, 'or')}"
    return f"{name} is selected from {join_list(phrases)}"


def _clauses(spec: mk.MarkushSpec, nar: Narrowing) -> str:
    parts = [_clause(n, cl, spec.variables[n].kind) for n, cl in nar.restrictions.items()]
    return parts[0] if len(parts) == 1 else "; ".join(parts[:-1]) + "; and " + parts[-1]


# =============================================================================== coverage of the compounds
def _split_by_coverage(ctx: SectionContext) -> tuple[list[str], list[str], list[ValidationIssue]]:
    """(covered ids, uncovered ids, issues); coverage is computed by ``markush.core.covers``."""
    covered: list[str] = []
    uncovered: list[str] = []
    issues: list[ValidationIssue] = []
    for c in _ordered_compounds(ctx):
        if not ctx.check_coverage:
            covered.append(c.id)
            continue
        mol = Chem.MolFromSmiles(c.smiles) if c.smiles else None
        if mol is None:
            code = "COVERAGE_UNKNOWN" if not c.smiles else "COMPOUND_BAD_SMILES"
            issues.append(_issue("warning", code, f"compound {c.id}: structure "
                                 f"{'missing' if not c.smiles else 'not parsable'}; Markush coverage not checked, "
                                 "the compound is claimed separately", [c.id]))
            uncovered.append(c.id)
            continue
        ok, reasons = mk.covers(ctx.spec, mol, c.id)
        if ok:
            covered.append(c.id)
        else:
            issues.append(_issue("warning", "COMPOUND_NOT_COVERED",
                                 f"compound {c.id} is not covered by the Markush claim: {'; '.join(reasons)}", [c.id]))
            uncovered.append(c.id)
    return covered, uncovered, issues


def _compound_items(ids: Sequence[str]) -> str:
    return join_list([f"compound {ph('cmpd', i)}" for i in ids])


# =============================================================================== claims
def _compound_ref(last: int) -> str:
    return "the compound of claim 1" if last == 1 else f"the compound of any one of claims 1 to {last}"


def claims(ctx: SectionContext) -> ClaimsResult:
    """Claim set: 1 = Markush claim; dependent claims that only narrow; specific compounds by ``{{cmpd:ID}}``
    (covered ones depend on claim 1, uncovered ones form an independent claim); composition; method(s) of use.
    Deterministic, never polished by an LLM. Raises nothing; problems are returned as issues."""
    issues = _definition_issues(ctx.spec)
    label = ctx.formula_label
    result: list[Claim] = [Claim(number=1, text=(
        f"A compound of Formula ({label}), or a pharmaceutically acceptable salt thereof,\n"
        f"{ph('formula', label)}\n{_definition_block(ctx.spec)}"))]
    accepted, nissues = _accepted_narrowings(ctx)
    issues += nissues
    for acc in accepted:
        result.append(Claim(number=acc.number, depends_on=[acc.parent], text=(
            f"The compound of claim {acc.parent}, wherein {_clauses(ctx.spec, acc.narrowing)}.")))
    covered, uncovered, cissues = _split_by_coverage(ctx)
    issues += cissues
    if len(covered) == 1:
        result.append(Claim(number=len(result) + 1, depends_on=[1], text=(
            f"The compound of claim 1, wherein the compound is compound {ph('cmpd', covered[0])}.")))
    elif covered:
        result.append(Claim(number=len(result) + 1, depends_on=[1], text=(
            "The compound of claim 1, or a pharmaceutically acceptable salt thereof, selected from the group "
            f"consisting of {_compound_items(covered)}.")))
    if len(uncovered) == 1:
        result.append(Claim(number=len(result) + 1, text=(
            "A compound, or a pharmaceutically acceptable salt thereof, which is "
            f"compound {ph('cmpd', uncovered[0])}.")))
    elif uncovered:
        result.append(Claim(number=len(result) + 1, text=(
            "A compound, or a pharmaceutically acceptable salt thereof, selected from the group consisting of "
            f"{_compound_items(uncovered)}.")))
    last = len(result)
    deps = list(range(1, last + 1))
    ref = _compound_ref(last)
    result.append(Claim(number=last + 1, depends_on=deps, text=(
        f"A pharmaceutical composition comprising {ref}, or a pharmaceutically acceptable salt thereof, and a "
        "pharmaceutically acceptable carrier or excipient.")))
    use = ctx.use
    if use.target:
        result.append(Claim(number=len(result) + 1, depends_on=deps, text=(
            f"A method of inhibiting {use.target} in a subject, comprising administering to the subject an "
            f"effective amount of {ref}, or a pharmaceutically acceptable salt thereof.")))
    if use.disease or not use.target:
        what = use.disease or "a disease or disorder"
        result.append(Claim(number=len(result) + 1, depends_on=deps, text=(
            f"A method of treating {what} in a subject in need thereof, comprising administering to the subject a "
            f"therapeutically effective amount of {ref}, or a pharmaceutically acceptable salt thereof.")))
        if not use.target and not use.disease:
            issues.append(_issue("warning", "USE_NOT_SPECIFIED",
                                 "neither target nor disease given (UseSpec); a generic method claim is written"))
    issues += check_claims(result, ctx.spec, {c.id for c in ctx.compounds})
    text = "\n\n".join(f"{c.number}. {c.text}" for c in result)
    return ClaimsResult(claims=result, text=text, issues=_dedupe(issues))


def check_claims(claim_list: Sequence[Claim], spec: mk.MarkushSpec, known_ids: set[str] | None = None) -> list[ValidationIssue]:
    """Validate a claim set: dependencies point to earlier existing claims, variables named after ``wherein`` exist
    in the spec, ``{{cmpd:ID}}`` refer to ``known_ids`` (if given) and claim 1 defines every spec variable."""
    issues: list[ValidationIssue] = []
    numbers = {c.number for c in claim_list}
    for c in claim_list:
        for d in c.depends_on:
            if d >= c.number or d not in numbers:
                issues.append(_issue("error", "CLAIM_BAD_DEPENDENCY",
                                     f"claim {c.number} depends on claim {d}", [str(c.number)]))
        if "wherein" in c.text:
            tail = _FORMULA.sub(" ", _PLACEHOLDER.sub(" ", c.text.split("wherein", 1)[1]))
            for tok in dict.fromkeys(_VAR_TOKEN.findall(tail)):
                if re.fullmatch(r"C\d+", tok):  # carbon counts of class labels
                    continue
                if tok not in spec.variables:
                    issues.append(_issue("error", "CLAIM_UNKNOWN_VARIABLE",
                                         f"claim {c.number} refers to variable {tok}, which is not in the spec",
                                         [str(c.number), tok]))
        if known_ids is not None:
            for cid in dict.fromkeys(_CMPD.findall(c.text)):
                if cid not in known_ids:
                    issues.append(_issue("error", "CLAIM_UNKNOWN_COMPOUND",
                                         f"claim {c.number} refers to unknown compound {cid}", [str(c.number), cid]))
    if claim_list:
        first = min(claim_list, key=lambda c: c.number)
        for name in spec.variables:
            if not re.search(rf"\b{re.escape(name)}\b", first.text):
                issues.append(_issue("error", "CLAIM1_VARIABLE_MISSING",
                                     f"claim {first.number} does not define variable {name}", [name]))
    return issues


# =============================================================================== LLM polishing
def _protected_tokens(text: str) -> Counter[str]:
    """Tokens that must survive polishing: anything with a digit and acronyms (2+ capital letters)."""
    out: Counter[str] = Counter()
    for tok in _TOKEN.findall(_PLACEHOLDER.sub(" ", text)):
        if any(ch.isdigit() for ch in tok) or sum(ch.isupper() for ch in tok) >= 2:
            out[tok] += 1
    return out


def check_preserved(original: str, polished: str) -> list[str]:
    """Problems found when comparing an LLM-polished paragraph with the template original (empty list = ok).
    Required: identical multiset of placeholders, of tokens with digits / acronyms, of formula labels and
    category letters; no new citations; same number of lines; length within 0.4x-2.5x."""
    problems: list[str] = []
    if not polished.strip():
        return ["empty answer"]
    if Counter(_PLACEHOLDER.findall(original)) != Counter(_PLACEHOLDER.findall(polished)):
        problems.append("placeholders changed")
    po, pp = _protected_tokens(original), _protected_tokens(polished)
    if po != pp:
        diff = sorted(((po - pp) + (pp - po)).keys())
        problems.append(f"numbers or technical tokens changed: {', '.join(diff)}")
    if Counter(_FORMULA.findall(original)) != Counter(_FORMULA.findall(polished)):
        problems.append("formula label changed")
    if Counter(_CATEGORY.findall(original)) != Counter(_CATEGORY.findall(polished)):
        problems.append("category letter changed")
    if _CITATION.search(polished) and not _CITATION.search(original):
        problems.append("citation added")
    if original.count("\n") != polished.count("\n"):
        problems.append("line structure changed")
    ratio = len(polished) / max(len(original), 1)
    if ratio > 2.5 or ratio < 0.4:
        problems.append(f"length changed too much (x{ratio:.1f})")
    return problems


def polish_paragraph(text: str, client: llm.LLMClient | None = None) -> PolishOutcome:
    """Ask the LLM (``llm.complete_text``) to reword ONE connecting paragraph. The answer is accepted only if
    :func:`check_preserved` finds no problems; otherwise (or if the call fails) the original is returned."""
    try:
        out = llm.complete_text(_POLISH_PROMPT + text, system=POLISH_SYSTEM, client=client)
    except (llm.LLMError, OSError) as exc:
        return PolishOutcome(text=text, used=False, problems=[f"LLM call failed: {exc}"], failed=True)
    out = out.strip()
    problems = check_preserved(text, out)
    if problems:
        return PolishOutcome(text=text, used=False, problems=problems)
    return PolishOutcome(text=out, used=True)


def _assemble(paras: Sequence[_Para], polish: bool, client: llm.LLMClient | None) -> tuple[str, list[ValidationIssue], int, int]:
    issues: list[ValidationIssue] = []
    polished = rejected = 0
    out: list[str] = []
    for p in _para_join(paras):
        text = p.text
        if polish and p.polish:
            oc = polish_paragraph(p.text, client)
            ref = p.text[:60]
            if oc.used:
                text, polished = oc.text, polished + 1
            else:
                rejected += 1
                code = "POLISH_FAILED" if oc.failed else "POLISH_REJECTED"
                issues.append(_issue("warning", code, "LLM polishing not applied, template text kept: "
                                     + "; ".join(oc.problems), [ref]))
        out.append(text)
    return "\n\n".join(out), issues, polished, rejected


# =============================================================================== activity data
def activity_from_results(results: Sequence[AssayResult]) -> tuple[dict[tuple[str, str], ActivityCell], list[ValidationIssue]]:
    """Cells from results that carry ``compound_id`` and a ``category`` assigned by binning. Several results of one
    (compound, assay) are merged; conflicting categories give no category and ACTIVITY_CONFLICT."""
    cells: dict[tuple[str, str], ActivityCell] = {}
    conflicted: set[tuple[str, str]] = set()
    unlinked: list[str] = []
    for r in results:
        if not r.compound_id:
            unlinked.append(r.compound_ref or "?")
            continue
        key = (r.compound_id, r.assay_id)
        cell = cells.get(key)
        if cell is None:
            cells[key] = ActivityCell(category=r.category, sources=[r.source])
            continue
        if r.category is not None and key not in conflicted:
            if cell.category is None:
                cell.category = r.category
            elif cell.category != r.category:
                cell.category = None
                conflicted.add(key)
        if r.source not in cell.sources:
            cell.sources.append(r.source)
    issues: list[ValidationIssue] = []
    if unlinked:
        issues.append(_issue("warning", "RESULT_NOT_LINKED",
                             f"{len(unlinked)} result(s) have no compound_id and are not in the tables",
                             sorted(set(unlinked))))
    if conflicted:
        issues.append(_issue("warning", "ACTIVITY_CONFLICT", "results of one compound fall into different categories; "
                             "no category is shown", [f"{c}:{a}" for c, a in sorted(conflicted)]))
    return cells, issues


def activity_from_binning(
    binning: Any, results: Sequence[AssayResult] | None = None
) -> tuple[dict[tuple[str, str], ActivityCell], list[ValidationIssue]]:
    """Cells from a ``bio.binning.BinningResult`` (duck-typed: ``.cells`` = ``{(compound, assay): cell}`` with
    ``cell.category``). Category ``'unclassified'`` or None gives an empty cell (ACTIVITY_UNCLASSIFIED for the
    former). ``results`` (optional) supplies the sources of every cell."""
    src: dict[tuple[str, str], list[Source]] = {}
    for r in results or []:
        if r.compound_id:
            src.setdefault((r.compound_id, r.assay_id), [])
            if r.source not in src[(r.compound_id, r.assay_id)]:
                src[(r.compound_id, r.assay_id)].append(r.source)
    cells: dict[tuple[str, str], ActivityCell] = {}
    unclassified: list[str] = []
    for key, c in binning.cells.items():
        cat = getattr(c, "category", None)
        if cat == "unclassified":
            unclassified.append(f"{key[0]}:{key[1]}")
            cat = None
        cells[(key[0], key[1])] = ActivityCell(category=cat, sources=list(src.get(key, [])))
    issues = []
    if unclassified:
        issues.append(_issue("warning", "ACTIVITY_UNCLASSIFIED",
                             "values that could not be assigned to a category are left empty", unclassified))
    return cells, issues


def _factor(unit: str) -> float:
    return _UNIT_FACTORS.get(unit, 1.0)


def _sorted_bins(bins: Sequence[ActivityBin]) -> list[ActivityBin]:
    return sorted(bins, key=lambda b: float("-inf") if b.min is None else b.min * _factor(b.unit))


def format_legend(bins: Sequence[ActivityBin], measure: str = "IC50") -> str:
    """``'A: IC50 < 50 nM; B: 50 nM \u2264 IC50 < 1000 nM; C: IC50 \u2265 1000 nM'`` for the bins of ONE assay
    (same format as ``bio.binning.legend_text``)."""
    parts = []
    for b in _sorted_bins(bins):
        if b.min is None and b.max is None:
            parts.append(f"{b.label}: any {measure}")
        elif b.min is None:
            parts.append(f"{b.label}: {measure} < {_num(b.max or 0)} {b.unit}")
        elif b.max is None:
            parts.append(f"{b.label}: {measure} \u2265 {_num(b.min)} {b.unit}")
        else:
            parts.append(f"{b.label}: {_num(b.min)} {b.unit} \u2264 {measure} < {_num(b.max)} {b.unit}")
    return "; ".join(parts)


def _range_phrase(b: ActivityBin) -> str | None:
    if b.min is None and b.max is None:
        return None
    if b.min is None:
        return f"of less than {_num(b.max or 0)} {b.unit}"
    if b.max is None:
        return f"of {_num(b.min)} {b.unit} or more"
    return f"of {_num(b.min)} {b.unit} or more and less than {_num(b.max)} {b.unit}"


def _assay_infos(ctx: SectionContext) -> list[AssayInfo]:
    if ctx.assays:
        return list(ctx.assays)
    ids = list(dict.fromkeys(a for _, a in ctx.activity))
    return [AssayInfo(id=a, label=a, measure="activity") for a in ids]


def _best_category_sentences(ctx: SectionContext) -> list[str]:
    out = []
    ordered = _ordered_compounds(ctx)
    for info in _assay_infos(ctx):
        if info.measure.upper() not in _LOWER_IS_BETTER:
            continue
        bins = _sorted_bins([b for b in ctx.bins if b.assay_id == info.id])
        if not bins:
            continue
        top = bins[0]
        rng = _range_phrase(top)
        ids = [c.id for c in ordered
               if (cell := ctx.activity.get((c.id, info.id))) is not None and cell.category == top.label]
        if not ids or rng is None:
            continue
        noun = "compound" if len(ids) == 1 else "compounds"
        verb = "showed"
        out.append(f"In the {info.label} assay, {noun} {join_list([ph('cmpd', i) for i in ids])} {verb} "
                   f"{info.measure} values {rng} (category {top.label}).")
    return out


# =============================================================================== example blocks
def _fmt_value(v: Any) -> str | None:
    if v is None or v == "" or v == []:
        return None
    if isinstance(v, (str, int, float)):
        return str(v)
    if isinstance(v, (list, tuple)) and all(isinstance(x, (str, int, float)) for x in v):
        return ", ".join(str(x) for x in v)
    return None


def _analytics_lines(analytics: Mapping[str, Any], ref: str, issues: list[ValidationIssue]) -> list[str]:
    lines: list[str] = []
    mh = _fmt_value(analytics.get("mh"))
    if mh:
        lines.append(f"LC-MS: [M+H]+ = {mh}")
    for key, value in analytics.items():
        if key in _SKIP_ANALYTICS:
            continue
        text = _fmt_value(value)
        if text is None:
            if value not in (None, "", []):
                issues.append(_issue("warning", "ANALYTICS_UNRENDERABLE",
                                     f"analytics field {key!r} of {ref} has a nested value and is not rendered", [ref, key]))
            continue
        label = _ANALYTICS_LABELS.get(key.lower()) or _label_words(key)
        lines.append(text if label.upper() in text[: len(label) + 8].upper() else f"{label}: {text}")
    return lines


def _label_words(key: str) -> str:
    """'¹h_ямр' -> '¹H NMR': the analytics label is written in the language of the application."""
    words = key.replace("_", " ").split()
    out = [_LABEL_WORDS.get(w.lower(), w.upper() if len(w) <= 4 else w) for w in words]
    # 'lc ms' / 'lc ms esi' -> 'LC-MS ESI'
    joined = " ".join(out)
    return joined.replace("LC MS", "LC-MS").replace("13C NMR", "13C NMR")


_DECIMAL = re.compile(r"\d+\.\d+")


def _numbers(text: str) -> list[float]:
    """Decimal numbers of a procedure (masses are written with a decimal point after ingest)."""
    out = []
    for m in _DECIMAL.findall(text):
        try:
            out.append(float(m))
        except ValueError:
            continue
    return out


def _found_mh(analytics: Mapping[str, Any]) -> list[float]:
    raw = analytics.get("mh")
    items = raw if isinstance(raw, (list, tuple)) else [raw]
    out = []
    for x in items:
        try:
            out.append(float(x))
        except (TypeError, ValueError):
            continue
    return out


def _entry(rec: SynthesisRecord, ref: str, issues: list[ValidationIssue]) -> ExampleEntry:
    if _CYRILLIC.search(rec.text):
        issues.append(_issue("warning", "PROCEDURE_NOT_ENGLISH",
                             f"the procedure of {ref} is not in English; it is reproduced verbatim", [ref]))
    lines = []
    if rec.yield_pct is not None:
        lines.append(f"Yield: {_num(rec.yield_pct)}%.")
    lines += _analytics_lines(rec.analytics, ref, issues)
    return ExampleEntry(procedure=rec.text, yield_pct=rec.yield_pct, lines=lines, source=rec.source)


def _calc_mh(smiles: str | None) -> float | None:
    mol = Chem.MolFromSmiles(smiles) if smiles else None
    return round(Descriptors.ExactMolWt(mol) + PROTON_MASS, 4) if mol is not None else None


def build_example_blocks(ctx: SectionContext) -> tuple[list[ExampleBlock], list[ValidationIssue]]:
    """Examples blocks: intermediates first (records without compound_id), then one block per compound that has
    a synthesis record, in patent-number order if all numbers are assigned, else in input order. Formulas and
    calculated [M+H]+ come from RDKit; the found [M+H]+ is compared with it (MH_MISMATCH)."""
    issues: list[ValidationIssue] = []
    by_compound: dict[str, list[SynthesisRecord]] = {}
    inter: list[SynthesisRecord] = []
    known = {c.id for c in ctx.compounds}
    for rec in ctx.syntheses:
        if rec.compound_id is None:
            inter.append(rec)
        elif rec.compound_id in known:
            by_compound.setdefault(rec.compound_id, []).append(rec)
        else:
            issues.append(_issue("warning", "SYNTHESIS_COMPOUND_UNKNOWN",
                                 f"synthesis record for unknown compound {rec.compound_id} is skipped "
                                 f"({rec.source.file}, {rec.source.location})", [rec.compound_id]))
    blocks: list[ExampleBlock] = []
    if ctx.include_intermediates:
        for rec in inter:
            ref = rec.compound_ref or "intermediate"
            title = f"Synthesis of {rec.compound_ref}" if rec.compound_ref else "Synthesis of an intermediate"
            blocks.append(ExampleBlock(heading=f"## {title}", compound_id=None, name=None, formula=None,
                                       calc_mh=None, entries=[_entry(rec, ref, issues)]))
    missing_syn: list[str] = []
    calc_by_id = {c.id: _calc_mh(c.smiles) for c in ctx.compounds}
    for c in _ordered_compounds(ctx):
        recs = by_compound.get(c.id)
        if not recs:
            missing_syn.append(c.id)
            continue
        mol = Chem.MolFromSmiles(c.smiles) if c.smiles else None
        formula = rdMolDescriptors.CalcMolFormula(mol) if mol is not None else None
        calc = calc_by_id[c.id]
        if mol is None:
            issues.append(_issue("warning", "NO_STRUCTURE", f"compound {c.id} has no valid structure; "
                                 "no formula is given", [c.id]))
        entries = [_entry(r, c.id, issues) for r in recs]
        if formula and ctx.include_formula_line:
            entries[-1].lines.insert(1 if entries[-1].yield_pct is not None else 0, f"Molecular formula: {formula}.")
        if calc is not None:
            found = [f for r in recs for f in _found_mh(r.analytics)]
            # a multi-step procedure also lists the masses of its intermediates; the label is only suspect when
            # the mass of the final compound appears nowhere in the record
            in_text = any(abs(v - calc) <= MH_TOLERANCE for r in recs for v in _numbers(r.text))
            if found and not in_text and not any(abs(f - calc) <= MH_TOLERANCE for f in found):
                # idea from another Biosborka team (burokratin): match the found mass against every structure
                fits = sorted(o for o, m in calc_by_id.items()
                              if o != c.id and m is not None and any(abs(f - m) <= MH_TOLERANCE for f in found))
                hint = f"; it fits compound(s) {', '.join(fits)} - check for swapped labels" if fits else ""
                issues.append(_issue("warning", "MH_MISMATCH",
                                     f"compound {c.id}: found [M+H]+ {found} differs from the calculated "
                                     f"{calc:.2f} by more than {MH_TOLERANCE}{hint}", [c.id, *fits]))
        name = _display_name(c)
        heading = f"## Example {ph('cmpd', c.id)}" + (f": {name}" if name else "")
        blocks.append(ExampleBlock(heading=heading, compound_id=c.id, name=name, formula=formula,
                                   calc_mh=calc, entries=entries))
    if missing_syn:
        issues.append(_issue("warning", "NO_SYNTHESIS",
                             f"{len(missing_syn)} compound(s) have no synthesis record and no Example", missing_syn))
    return blocks, issues


def _block_paras(b: ExampleBlock) -> list[_Para]:
    head = b.heading + (f"\n{ph('structure', b.compound_id)}" if b.compound_id else "")
    paras = [_Para(head)]
    for e in b.entries:
        paras.append(_Para(e.procedure))
        if e.lines:
            paras.append(_Para("\n".join(e.lines)))
    return paras


# =============================================================================== activity table
def _activity_paras(ctx: SectionContext, issues: list[ValidationIssue]) -> tuple[list[_Para], list[Source]]:
    infos = _assay_infos(ctx)
    if not infos or not ctx.activity:
        return [], []
    known = {c.id for c in ctx.compounds}
    ghosts = sorted({cid for cid, _ in ctx.activity if cid not in known})
    if ghosts:
        issues.append(_issue("warning", "ACTIVITY_COMPOUND_UNKNOWN",
                             "activity for compounds that are not in the compound list is skipped", ghosts))
    header = ["Example No."] + [a.label for a in infos]
    rows: list[str] = [f"| {' | '.join(header)} |", f"| {' | '.join('---' for _ in header)} |"]
    sources: list[Source] = []
    missing: list[str] = []
    for c in _ordered_compounds(ctx):
        cells = [ctx.activity.get((c.id, a.id)) for a in infos]
        if all(x is None for x in cells):
            continue
        vals = []
        for a, cell in zip(infos, cells):
            if cell is None or cell.category is None:
                missing.append(f"{c.id}:{a.id}")
            vals.append(cell.category if cell is not None and cell.category is not None else "")
            sources += cell.sources if cell is not None else []
        rows.append(f"| {' | '.join([ph('cmpd', c.id), *vals])} |")
    if missing:
        issues.append(_issue("warning", "ACTIVITY_MISSING",
                             "no activity category for these compound:assay pairs; the table cell is left empty", missing))
    paras = [_Para("## Biological activity"),
             _Para(f"Table {ACTIVITY_TABLE_NUMBER}. Biological activity of the exemplified compounds."),
             _Para("\n".join(rows))]
    paras += _legend_paras(ctx, infos, issues)
    if missing:
        paras.append(_Para("A blank cell indicates that no category was assigned."))
    return paras, sources


def _legend_paras(ctx: SectionContext, infos: Sequence[AssayInfo], issues: list[ValidationIssue]) -> list[_Para]:
    legends: list[tuple[AssayInfo, str]] = []
    no_bins: list[str] = []
    for a in infos:
        bins = [b for b in ctx.bins if b.assay_id == a.id]
        if bins:
            legends.append((a, format_legend(bins, a.measure)))
        else:
            no_bins.append(a.id)
    if no_bins:
        issues.append(_issue("warning", "NO_BINS", "no activity bins for these assays; no legend is written", no_bins))
    if not legends:
        return []
    if len({text for _, text in legends}) == 1:
        return [_Para(f"Activity categories: {legends[0][1]}")]
    lines = ["Activity categories:"] + [f"{a.label}: {text}" for a, text in legends]
    return [_Para("\n".join(lines))]


# =============================================================================== sections
def _embodiments(ctx: SectionContext) -> tuple[list[_Para], list[ValidationIssue]]:
    accepted, issues = _accepted_narrowings(ctx)
    paras = [_Para(f"In some embodiments of Formula ({ctx.formula_label}), {_clauses(ctx.spec, a.narrowing)}.")
             for a in accepted]
    return paras, issues


def _use_paras(ctx: SectionContext) -> tuple[list[_Para], list[ValidationIssue]]:
    use, issues = ctx.use, []
    tail = "a compound described herein, or a pharmaceutically acceptable salt thereof."
    paras = []
    if use.target:
        paras.append(_Para(f"In another aspect, provided herein is a method of inhibiting {use.target} in a subject, "
                           f"comprising administering to the subject an effective amount of {tail}", True))
    if use.disease or not use.target:
        paras.append(_Para(f"In another aspect, provided herein is a method of treating "
                           f"{use.disease or 'a disease or disorder'} in a subject in need thereof, comprising "
                           f"administering to the subject a therapeutically effective amount of {tail}", True))
        if not use.disease and not use.target:
            issues.append(_issue("warning", "USE_NOT_SPECIFIED",
                                 "neither target nor disease given (UseSpec); a generic method claim is written"))
    return paras, issues


def summary(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult:
    """SUMMARY: aspects of the invention (compound of Formula (I), embodiments, specific compounds, composition,
    methods, most potent activity category per assay). Templates only; with ``polish=True`` the connecting
    sentences may be reworded by the LLM (see :func:`polish_paragraph`)."""
    label = ctx.formula_label
    emb, issues = _embodiments(ctx)
    issues = issues + _definition_issues(ctx.spec)
    paras = [
        _Para(f"In one aspect, provided herein is a compound of Formula ({label}), or a pharmaceutically "
              "acceptable salt thereof:", True),
        _Para(ph("formula", label)),
        _Para(_definition_block(ctx.spec)),
        *emb,
    ]
    ids = [c.id for c in _ordered_compounds(ctx)]
    if len(ids) == 1:
        paras.append(_Para(f"In another aspect, provided herein is compound {ph('cmpd', ids[0])}, or a "
                           "pharmaceutically acceptable salt thereof.", True))
    elif ids:
        paras.append(_Para("In another aspect, provided herein is a compound selected from the group consisting of "
                           f"{_compound_items(ids)}, or a pharmaceutically acceptable salt thereof.", True))
    paras.append(_Para("In another aspect, provided herein is a pharmaceutical composition comprising a compound "
                       "described herein, or a pharmaceutically acceptable salt thereof, and a pharmaceutically "
                       "acceptable carrier or excipient.", True))
    use_paras, use_issues = _use_paras(ctx)
    paras += use_paras
    paras += [_Para(s, True) for s in _best_category_sentences(ctx)]
    text, pissues, polished, rejected = _assemble(paras, polish, client)
    return SectionResult(text=text, issues=_dedupe(issues + use_issues + pissues), polished=polished,
                         rejected=rejected, sources=_unique_sources(_activity_sources(ctx)))


def _activity_sources(ctx: SectionContext) -> list[Source]:
    return [s for cell in ctx.activity.values() for s in cell.sources]


def detailed_description(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult:
    """DETAILED DESCRIPTION: the Markush formula with its substituent definitions (identical to claim 1),
    embodiments (the narrowings) and the list of exemplified compounds."""
    label = ctx.formula_label
    emb, issues = _embodiments(ctx)
    issues = issues + _definition_issues(ctx.spec)
    paras = [
        _Para(f"In one aspect, the disclosure provides a compound represented by Formula ({label}), or a "
              "pharmaceutically acceptable salt thereof:", True),
        _Para(ph("formula", label)),
        _Para(_definition_block(ctx.spec)),
        *emb,
    ]
    covered, uncovered, cissues = _split_by_coverage(ctx)
    issues += cissues
    ids = covered + uncovered
    if ids:
        sentence = (f"Non-limiting examples of compounds of Formula ({label}) are {_compound_items(ids)}.")
        if ctx.activity and _assay_infos(ctx):
            sentence += f" Biological data for these compounds are presented in Table {ACTIVITY_TABLE_NUMBER}."
        paras.append(_Para(sentence, True))
    text, pissues, polished, rejected = _assemble(paras, polish, client)
    return SectionResult(text=text, issues=_dedupe(issues + pissues), polished=polished, rejected=rejected)


def examples(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionResult:
    """EXAMPLES: synthesis procedures (verbatim from the source) with structure placeholders, yields, RDKit
    formulas and analytics; assay protocols (verbatim); the activity table with legend. Only the one-sentence
    introduction may be polished."""
    blocks, issues = build_example_blocks(ctx)
    paras = [_Para("The following examples are offered to illustrate, but not to limit, the claimed disclosure.", True)]
    sources: list[Source] = []
    if blocks:
        paras.append(_Para("## Chemical synthesis"))
    for b in blocks:
        paras += _block_paras(b)
        sources += b.sources
    protocol_ids = {p.id for p in ctx.protocols}
    for a in ctx.assays:
        if a.protocol_id and a.protocol_id not in protocol_ids:
            issues.append(_issue("warning", "ASSAY_PROTOCOL_MISSING",
                                 f"assay {a.id} refers to unknown protocol {a.protocol_id}", [a.id, a.protocol_id]))
    if ctx.protocols:
        paras.append(_Para("## Biological assays"))
    for n, p in enumerate(ctx.protocols, 1):
        if _CYRILLIC.search(p.text):
            issues.append(_issue("warning", "PROCEDURE_NOT_ENGLISH",
                                 f"the protocol {p.id} is not in English; it is reproduced verbatim", [p.id]))
        named = p.name and not _CYRILLIC.search(p.name) and not re.search(r"\(\d+\)$|\.(?:docx?|txt|pdf|md)$", p.name)
        paras += [_Para(f"## Assay A{n}: {p.name}" if named else f"## Assay A{n}"), _Para(p.text)]
        sources.append(p.source)
    act_paras, act_sources = _activity_paras(ctx, issues)
    paras += act_paras
    text, pissues, polished, rejected = _assemble(paras, polish, client)
    return SectionResult(text=text, issues=_dedupe(issues + pissues), sources=_unique_sources(sources + act_sources),
                         polished=polished, rejected=rejected)


def technical_field(ctx: SectionContext) -> str:
    """TECHNICAL FIELD: one template sentence (no LLM)."""
    use = ctx.use
    tail = ""
    if use.target and use.disease:
        tail = f", and their use for inhibiting {use.target} and for treating {use.disease}"
    elif use.target:
        tail = f", and their use for inhibiting {use.target}"
    elif use.disease:
        tail = f", and their use for treating {use.disease}"
    return (f"The present disclosure relates to compounds of Formula ({ctx.formula_label}) and pharmaceutically "
            f"acceptable salts thereof, to pharmaceutical compositions comprising them{tail}.")


def abstract(ctx: SectionContext) -> str:
    """ABSTRACT: template text built from the facts of the run (no LLM), at most ~150 words."""
    use = ctx.use
    n_ex = len({r.compound_id for r in ctx.syntheses if r.compound_id})
    uses = []
    if use.target:
        uses.append(f"inhibiting {use.target}")
    if use.disease:
        uses.append(f"treating {use.disease}")
    text = (f"Provided herein are compounds of Formula ({ctx.formula_label}), or pharmaceutically acceptable salts "
            f"thereof, and pharmaceutical compositions comprising them")
    text += f", as well as methods of using them for {' and '.join(uses)}." if uses else "."
    if n_ex:
        text += (f" The disclosure includes {n_ex} synthetic examples with analytical characterization"
                 + (" and biological activity data." if ctx.activity else "."))
    return text


def build_sections(ctx: SectionContext, *, polish: bool = False, client: llm.LLMClient | None = None) -> SectionsBundle:
    """All four parts (+ template Technical Field and Abstract). ``polish``/``client`` apply to summary, detailed
    description and examples; claims are always template-only."""
    return SectionsBundle(
        summary=summary(ctx, polish=polish, client=client),
        detailed_description=detailed_description(ctx, polish=polish, client=client),
        examples=examples(ctx, polish=polish, client=client),
        claims=claims(ctx),
        technical_field=technical_field(ctx),
        abstract=abstract(ctx),
    )


def store_in_draft(draft: PatentDraft, bundle: SectionsBundle) -> None:
    """Write the bundle into a :class:`~patentgen.models.PatentDraft`: ``sections`` (SUMMARY, DETAILED DESCRIPTION,
    EXAMPLES), ``claims`` and the issues. Issues with a code of this module from an earlier run are replaced."""
    draft.sections = {**draft.sections, **bundle.sections}
    draft.claims = list(bundle.claims.claims)
    draft.issues = [i for i in draft.issues if i.code not in ISSUE_CODES] + bundle.issues
