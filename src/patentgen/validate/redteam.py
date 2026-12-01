"""K5: Examiner red-team. An 'Examiner Objections' report on a draft claim set.

Nine deterministic detectors look for what a patent examiner would object to:

    1 UNSUPPORTED_CLASS     a substituent class of claim 1 with zero examples (written description / enablement)
    2 UNDEFINED_TERM        a vague term ('optionally substituted', 'about', ...) used without a definition (indefiniteness)
    3 NARROW_SIZE_SUPPORT   a size range such as C1-6 supported only by examples from a narrow sub-range
    4 BROADER_THAN_VARIANT  claim 1 is broader than the Markush variant the user selected
    5 NOT_NARROWING         a dependent claim that does not narrow its parent
    6 INACTIVE_IN_SCOPE     an example in the worst activity category inside the claimed scope (from K4)
    7 EXAMPLE_WITHOUT_ASSAY an example compound without any assay result
    8 ACTIVITY_CLIFF        two near-identical examples with very different activity (scope.cliffs)
    9 KNOWN_SCAFFOLD        an example scaffold already present in SureChEMBL/ChEMBL (novelty, offline)

Every finding has a severity, a location (claim or paragraph), evidence with numbers and a suggested fix.
An LLM may only rephrase a finding in examiner style (:func:`rephrase`); the rephrased text is accepted only
if every number, placeholder and label of the original survives (``render.sections.check_preserved``), and it
can never add or remove findings. This is a drafting aid, not legal advice.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field, replace
from typing import Any, Callable, Mapping, Sequence

from pydantic import BaseModel, ConfigDict, Field
from rdkit import Chem

from patentgen import llm as llm_mod
from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import AssayResult, Claim, ValidationIssue
from patentgen.novelty import DISCLAIMER as DISCLAIMER_NOVELTY
from patentgen.render.sections import check_preserved, class_phrase, join_list

__all__ = [
    "DISCLAIMER", "DETECTORS", "VAGUE_TERMS", "RedTeamConfig", "Finding", "RedTeamInput", "RedTeamReport",
    "detect_unsupported_classes", "detect_undefined_terms", "detect_narrow_size_support",
    "detect_broader_than_variant", "detect_not_narrowing", "detect_inactive_in_scope",
    "detect_examples_without_assay", "detect_activity_cliffs", "detect_known_scaffolds", "run_redteam", "rephrase", "to_markdown", "add_docx_section",
    "write_docx", "to_issues", "restrictions_from_ladder",
]

DISCLAIMER = ("This report is a drafting aid produced by automated checks. It is not legal advice and does not "
              "predict the outcome of examination.")

DETECTORS: dict[str, str] = {
    "UNSUPPORTED_CLASS": "Written description / enablement: class without examples",
    "UNDEFINED_TERM": "Indefiniteness: term used without definition",
    "NARROW_SIZE_SUPPORT": "Support: size range wider than the examples",
    "BROADER_THAN_VARIANT": "Scope: claim broader than the selected Markush variant",
    "NOT_NARROWING": "Dependent claim does not further limit its parent",
    "INACTIVE_IN_SCOPE": "Utility / enablement: inactive example inside the claimed scope",
    "EXAMPLE_WITHOUT_ASSAY": "Utility: example without biological data",
    "ACTIVITY_CLIFF": "Support: a near-identical example loses activity (scope generalises over a cliff)",
    "KNOWN_SCAFFOLD": "Novelty hint: the scaffold already appears in the patent literature",
}

#: vague terms an examiner asks to define; key = term searched in the text (case-insensitive, whole words)
VAGUE_TERMS: tuple[str, ...] = (
    "optionally substituted", "substituted", "about", "approximately", "substantially", "derivative",
    "analog", "analogue", "prodrug", "solvate", "effective amount", "therapeutically effective amount",
    "heteroaryl", "heterocycloalkyl", "heteroalkyl", "lower alkyl",
)

#: classes whose carbon-count range is a claimed size range (detector 3)
_SIZED_TYPES = frozenset({"alkyl", "haloalkyl", "alkoxy", "heteroalkyl", "alkenyl", "alkynyl", "cycloalkyl",
                          "heterocycloalkyl", "acyl", "sulfanyl", "sulfonyl", "amino"})
_TERM_FIX = {
    "optionally substituted": "list the substituents allowed on an 'optionally substituted' group and their number",
    "substituted": "list the allowed substituents",
    "effective amount": "define the amount by its effect or a dose range",
    "therapeutically effective amount": "define the amount by its effect or a dose range",
}

_SEVERITY_TO_ISSUE = {"high": "error", "medium": "warning", "low": "info"}
_SEVERITY_ORDER = {"high": 0, "medium": 1, "low": 2}


class RedTeamConfig(BaseModel):
    """Thresholds. ``min_size_support``: share of the claimed carbon range that the examples must span
    (detector 3); only chain-like classes with a closed range (alkyl, alkoxy, ... C1-6) are checked."""

    model_config = ConfigDict(extra="forbid")

    min_size_support: float = Field(0.5, gt=0.0, le=1.0)
    min_size_range: int = Field(3, ge=2)  # ranges spanning fewer carbon counts are not checked
    vague_terms: tuple[str, ...] = VAGUE_TERMS
    max_cliffs: int = Field(5, ge=1)  # only the steepest cliffs become objections
    check_text_sections: bool = True


@dataclass
class Finding:
    detector: str
    severity: str  # 'high' | 'medium' | 'low'
    location: str  # 'claim 1, R2' / 'claims 1, 3' / 'EXAMPLES, compound {{cmpd:x}}'
    objection: str
    evidence: str
    suggestion: str
    numbers: dict[str, float] = field(default_factory=dict)
    refs: list[str] = field(default_factory=list)
    rephrased: str | None = None

    @property
    def title(self) -> str:
        return DETECTORS.get(self.detector, self.detector)


@dataclass
class RedTeamInput:
    """What the detectors look at.

    ``claims`` the claim set (claim 1 = the Markush claim); ``spec`` the specification written in claim 1;
    ``table`` the R-group table of the example compounds; ``selected`` the Markush variant the user chose
    (detector 4; None = skip); ``glossary`` defined terms (term -> definition); ``sections`` the text sections
    (searched for vague terms and for definitions such as '"optionally substituted" means ...');
    ``restrictions`` claim number -> {variable: classes} for dependent Markush claims (detector 5; claims not
    listed are checked from their text); ``inactive`` K4 findings (``scope.sar.InactiveFinding``);
    ``results`` assay results with ``compound_id`` (detector 7); ``compound_ids`` the examples (default: the
    table index)."""

    claims: Sequence[Claim]
    spec: mk.MarkushSpec
    table: vr.RGroupTable | None = None
    selected: mk.MarkushSpec | None = None
    glossary: Mapping[str, str] = field(default_factory=dict)
    sections: Mapping[str, str] = field(default_factory=dict)
    restrictions: Mapping[int, Mapping[str, Sequence[mk.SubstituentClass]]] = field(default_factory=dict)
    inactive: Sequence[Any] | None = None
    results: Sequence[AssayResult] | None = None
    compound_ids: Sequence[str] | None = None
    cliffs: Sequence[Any] | None = None   # scope.cliffs.Cliff (detector 8; None = skip)
    novelty: Any | None = None            # novelty.NoveltyReport (detector 9; None = skip)


@dataclass
class RedTeamReport:
    findings: list[Finding]
    skipped: list[str]  # detectors that could not run (missing input)
    issues: list[ValidationIssue] = field(default_factory=list)

    def by_detector(self, name: str) -> list[Finding]:
        return [f for f in self.findings if f.detector == name]

    def counts(self) -> dict[str, int]:
        out = {s: 0 for s in _SEVERITY_ORDER}
        for f in self.findings:
            out[f.severity] += 1
        return out


def _issue(severity: str, code: str, message: str, refs: Sequence[str] = ()) -> ValidationIssue:
    return ValidationIssue(severity=severity, code=code, message=message, refs=list(refs))  # type: ignore[arg-type]


def _markush_claim(inp: RedTeamInput) -> int:
    return inp.claims[0].number if inp.claims else 1


def _obs(table: vr.RGroupTable, var: str) -> list[vr.Obs]:
    if var not in table.frame.columns:
        return []
    return [o for o in vr.observations(table.frame, var, []) if o.cls.type != "closure"]


def _members(cls: mk.SubstituentClass, obs: Sequence[vr.Obs]) -> list[vr.Obs]:
    return [o for o in obs if mk._class_accepts(cls, o.cls, o.mol)]


# =============================================================================== detector 1
def detect_unsupported_classes(inp: RedTeamInput) -> list[Finding]:
    """Classes of claim 1 that no example compound falls into."""
    if inp.table is None:
        return []
    c1 = _markush_claim(inp)
    out: list[Finding] = []
    for var, v in inp.spec.variables.items():
        if v.kind in ("atom", "index"):
            continue
        obs = _obs(inp.table, var)
        n_var = len(obs)
        for cls in v.allowed:
            if cls.type == "hydrogen" or _members(cls, obs):
                continue
            phrase = class_phrase(cls, v.kind)
            out.append(Finding(
                "UNSUPPORTED_CLASS", "high", f"claim {c1}, {var}",
                f"Claim {c1} allows {var} to be {phrase}, but none of the {n_var} examples has a group of this class.",
                f"{var}: 0 of {n_var} examples fall in '{cls.label}'.",
                f"Delete '{phrase}' from the definition of {var}, or add at least one example with such a group.",
                {"n_examples": 0, "n_compounds": n_var}, [var],
            ))
    return out


# =============================================================================== detector 2
def _defined(term: str, inp: RedTeamInput) -> bool:
    t = term.casefold()
    if any(k.casefold() == t for k in inp.glossary):
        return True
    pattern = re.compile(rf"(?:[\"“']{re.escape(term)}[\"”']|\bterm {re.escape(term)}\b)[^.]{{0,40}}\b(?:means|refers to|is defined)",
                         re.IGNORECASE)
    return any(pattern.search(txt) for txt in inp.sections.values())


def _term_re(term: str) -> re.Pattern[str]:
    return re.compile(rf"(?<![\w-]){re.escape(term)}(?![\w-])", re.IGNORECASE)


def detect_undefined_terms(inp: RedTeamInput, config: RedTeamConfig | None = None) -> list[Finding]:
    """Vague terms used in the claims (and, if configured, the sections) that are neither in the glossary nor
    defined in the text. A shorter term inside a longer one already found is not reported again
    ('substituted' within 'optionally substituted')."""
    cfg = config or RedTeamConfig()
    terms = sorted(cfg.vague_terms, key=len, reverse=True)
    out: list[Finding] = []
    for term in terms:
        if _defined(term, inp):
            continue
        rx = _term_re(term)
        longer = [t for t in terms if len(t) > len(term) and term.casefold() in t.casefold()]
        def hits(text: str) -> int:
            n = len(rx.findall(text))
            for lt in longer:
                n -= len(_term_re(lt).findall(text))
            return max(n, 0)
        where = [c.number for c in inp.claims if hits(c.text)]
        n_claims = sum(hits(c.text) for c in inp.claims)
        secs = [k for k, txt in inp.sections.items() if hits(txt)] if cfg.check_text_sections else []
        if not where and not secs:
            continue
        loc = (f"claims {', '.join(map(str, where))}" if len(where) > 1 else f"claim {where[0]}") if where else ", ".join(secs)
        out.append(Finding(
            "UNDEFINED_TERM", "medium" if where else "low", loc,
            f"The term '{term}' is used without a definition, so the scope of the claims is unclear.",
            f"'{term}' occurs {n_claims} time(s) in {len(where)} claim(s)"
            + (f" and in {', '.join(secs)}" if secs else "") + "; it is not in the glossary.",
            f"Add a definition of '{term}' to the Detailed Description"
            + (f" ({_TERM_FIX[term]})" if term in _TERM_FIX else "") + ", or replace it with specific wording.",
            {"n_occurrences": n_claims, "n_claims": len(where)}, [term],
        ))
    return out


# =============================================================================== detector 3
def detect_narrow_size_support(inp: RedTeamInput, config: RedTeamConfig | None = None) -> list[Finding]:
    """Carbon-count ranges of claim 1 whose examples span less than ``min_size_support`` of the range."""
    if inp.table is None:
        return []
    cfg = config or RedTeamConfig()
    c1 = _markush_claim(inp)
    out: list[Finding] = []
    for var, v in inp.spec.variables.items():
        if v.kind in ("atom", "index"):
            continue
        obs = _obs(inp.table, var)
        for cls in v.allowed:
            if cls.type not in _SIZED_TYPES or cls.max_c is None:
                continue
            lo, hi = cls.min_c, cls.max_c
            claimed = hi - lo + 1
            if claimed < cfg.min_size_range:
                continue
            mem = _members(cls, obs)
            if not mem:
                continue  # detector 1 reports it
            sizes = sorted({n for o in mem for n in (o.cls.min_c, o.cls.max_c if o.cls.max_c is not None else o.cls.min_c)})
            olo, ohi = sizes[0], sizes[-1]
            spanned = ohi - olo + 1
            share = spanned / claimed
            if share >= cfg.min_size_support:
                continue
            rng = f"C{lo}-{hi}"
            seen = f"C{olo}-{ohi}" if ohi != olo else f"C{olo}"
            phrase = class_phrase(cls, v.kind)
            out.append(Finding(
                "NARROW_SIZE_SUPPORT", "medium", f"claim {c1}, {var}",
                f"Claim {c1} defines {var} as {phrase} ({rng}), but the examples only have {seen} groups.",
                f"{var}: {len(mem)} example(s) in '{cls.label}' span {spanned} of {claimed} carbon counts "
                f"({share:.0%}).",
                f"Narrow the range to {seen} (or the nearest standard range), or add examples across the range.",
                {"claimed_min": lo, "claimed_max": hi, "observed_min": olo, "observed_max": ohi,
                 "n_examples": len(mem), "share": round(share, 3)}, [var],
            ))
    return out


# =============================================================================== detector 4
def detect_broader_than_variant(inp: RedTeamInput) -> list[Finding]:
    """Classes of claim 1 that lie in no class of the selected variant, and variables the variant lacks."""
    if inp.selected is None:
        return []
    c1 = _markush_claim(inp)
    out: list[Finding] = []
    sel = inp.selected.variables
    for var, v in inp.spec.variables.items():
        if var not in sel:
            out.append(Finding(
                "BROADER_THAN_VARIANT", "high", f"claim {c1}, {var}",
                f"Claim {c1} has a variable {var} that the selected Markush variant does not have.",
                f"{var} is not defined in the selected variant.",
                f"Remove {var} from claim {c1} or select a variant that defines it.", {}, [var]))
            continue
        extra = [c for c in v.allowed if not any(vr.class_subsumes(s, c) for s in sel[var].allowed)]
        if extra:
            phr = [class_phrase(c, v.kind) for c in extra]
            out.append(Finding(
                "BROADER_THAN_VARIANT", "high", f"claim {c1}, {var}",
                f"Claim {c1} allows {var} to be {join_list(phr, 'or')}, which the selected variant does not cover.",
                f"{var}: {len(extra)} of {len(v.allowed)} classes of claim {c1} lie outside the selected variant "
                f"({join_list([c.label for c in sel[var].allowed])}).",
                f"Restrict {var} in claim {c1} to the classes of the selected variant.",
                {"n_extra_classes": len(extra), "n_claim_classes": len(v.allowed)}, [var]))
    return out


# =============================================================================== detector 5
_DEP = re.compile(r"^\s*(?:The|A) compound (?:according to|of) claim (\d+),?\s*(.*)$", re.IGNORECASE | re.DOTALL)
_CLAUSE = re.compile(r"\b([A-Z][A-Za-z]?\d+[a-z]?)\s+is\s+(.+?)(?=;\s*(?:and\s+)?[A-Z][A-Za-z]?\d+[a-z]?\s+is\b|\.?\s*$)",
                     re.DOTALL)


def restrictions_from_ladder(ladder: Any, *, start: int = 2) -> dict[int, dict[str, list[mk.SubstituentClass]]]:
    """Claim number -> restrictions for the claims rendered by ``scope.sar.render_dependent_claims(ladder, start=start)``."""
    out: dict[int, dict[str, list[mk.SubstituentClass]]] = {}
    n = start
    for t in ladder.tiers:
        if t.name == "species":
            if t.species:
                n += 1
            continue
        if t.restrictions:
            out[n] = {k: list(v) for k, v in t.restrictions.items()}
            n += 1
    return out


def _parent_of(c: Claim) -> int | None:
    m = _DEP.match(c.text)
    if m:
        return int(m.group(1))
    return c.depends_on[0] if len(c.depends_on) == 1 else None


def _phrases(spec: mk.MarkushSpec, var: str, classes: Sequence[mk.SubstituentClass]) -> list[str]:
    kind = spec.variables[var].kind if var in spec.variables else "substituent"
    return sorted(class_phrase(c, kind) for c in classes)


def detect_not_narrowing(inp: RedTeamInput) -> list[Finding]:
    """Dependent claims that repeat their parent or widen it. Uses ``restrictions`` when given (exact check with
    ``class_subsumes``); otherwise compares the 'wherein' clauses of the claim text with the parent's definitions."""
    by_num = {c.number: c for c in inp.claims}
    c1 = _markush_claim(inp)
    effective: dict[int, dict[str, list[mk.SubstituentClass]]] = {
        c1: {k: list(v.allowed) for k, v in inp.spec.variables.items()}}
    out: list[Finding] = []
    seen_text: dict[str, int] = {}
    for c in sorted(inp.claims, key=lambda x: x.number):
        norm = re.sub(r"claim \d+", "claim N", c.text.strip().casefold())
        if c.number != c1 and norm in seen_text:
            out.append(Finding(
                "NOT_NARROWING", "medium", f"claim {c.number}",
                f"Claim {c.number} repeats claim {seen_text[norm]}.", "Identical wording apart from the claim reference.",
                f"Delete claim {c.number} or give it a further limitation.", {"duplicate_of": seen_text[norm]},
                [str(c.number)]))
        seen_text.setdefault(norm, c.number)
        parent = _parent_of(c)
        if c.number == c1 or parent is None or parent not in effective:
            continue
        base = effective[parent]
        restr = inp.restrictions.get(c.number)
        if restr is not None:
            widened = [f"{var}: {cl.label}" for var, classes in restr.items() for cl in classes
                       if not any(vr.class_subsumes(p, cl) for p in base.get(var, []))]
            same = all(_phrases(inp.spec, var, classes) == _phrases(inp.spec, var, base.get(var, []))
                       for var, classes in restr.items())
            eff = dict(base)
            eff.update({k: list(v) for k, v in restr.items()})
            effective[c.number] = eff
            if widened:
                out.append(Finding(
                    "NOT_NARROWING", "high", f"claim {c.number}",
                    f"Claim {c.number} depends on claim {parent} but allows groups outside claim {parent}.",
                    f"{len(widened)} class(es) not within claim {parent}: {', '.join(widened)}.",
                    f"Limit claim {c.number} to classes inside claim {parent}, or make it independent.",
                    {"n_widened": len(widened)}, [str(c.number), str(parent)]))
            elif same:
                out.append(_same_finding(c.number, parent))
            continue
        m = _DEP.match(c.text)
        tail = m.group(2) if m else ""
        if not tail.casefold().startswith("wherein") or "the compound is" in tail.casefold():
            continue
        clauses = dict(_CLAUSE.findall(tail[len("wherein"):]))
        if not clauses:
            continue
        defs = {var: join_list(_phrases(inp.spec, var, classes)) for var, classes in base.items()}
        if all(var in defs and _norm_phrase(text) == _norm_phrase(defs[var]) for var, text in clauses.items()):
            out.append(_same_finding(c.number, parent))
    return out


def _norm_phrase(s: str) -> list[str]:
    s = re.sub(r"^(?:selected from|independently selected from)\s+", "", s.strip().rstrip(".;").casefold())
    parts = re.split(r",\s*(?:and|or)\s+|,\s*|\s+(?:and|or)\s+", s)
    return sorted(p.strip() for p in parts if p.strip())


def _same_finding(num: int, parent: int) -> Finding:
    return Finding(
        "NOT_NARROWING", "medium", f"claim {num}",
        f"Claim {num} depends on claim {parent} but does not limit it further.",
        f"The definitions in claim {num} equal those already in claim {parent}.",
        f"Delete claim {num} or restrict at least one variable.", {}, [str(num), str(parent)])


# =============================================================================== detector 6
def detect_inactive_in_scope(inp: RedTeamInput) -> list[Finding]:
    """K4 findings (``scope.sar.InactiveFinding``) as objections."""
    out: list[Finding] = []
    c1 = _markush_claim(inp)
    for f in inp.inactive or []:
        cand = f.candidates[0] if f.candidates else None
        group = None if cand is None else ("hydrogen" if cand.is_hydrogen else "{{group:" + _plain(cand.group) + "}}")
        evidence = f"Compound {{{{cmpd:{f.compound_id}}}}} is in category {f.category} (the worst) and is covered by claim {c1}."
        nums: dict[str, float] = {}
        if cand is not None:
            evidence += (f" {cand.variable} = {group} occurs in {cand.n_with_group} example(s), "
                         f"{cand.n_worst_with_group} of them in category {f.category}.")
            nums = {"n_with_group": cand.n_with_group, "n_worst_with_group": cand.n_worst_with_group}
        fix = (f"Consider excluding {cand.variable} = {group} from the preferred embodiments, or explain the "
               "result in the description." if cand else "Explain the result in the description.")
        out.append(Finding(
            "INACTIVE_IN_SCOPE", "medium", f"claim {c1}; EXAMPLES, compound {{{{cmpd:{f.compound_id}}}}}",
            f"An example in the lowest activity category falls inside claim {c1}; the examiner may question that the "
            "whole scope has the asserted activity.", evidence, fix, nums,
            [f.compound_id] + ([cand.variable] if cand else [])))
    return out


def _plain(fragment: str) -> str:
    mol = Chem.MolFromSmiles(fragment, sanitize=False)
    if mol is None:
        return fragment
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(mol)


# =============================================================================== detector 7
def detect_examples_without_assay(inp: RedTeamInput) -> list[Finding]:
    """Example compounds with no assay value and no category in ``results``."""
    if inp.results is None:
        return []
    ids = list(inp.compound_ids) if inp.compound_ids is not None else (
        [str(i) for i in inp.table.frame.index] if inp.table is not None else [])
    have = {r.compound_id for r in inp.results if r.compound_id and (r.value is not None or r.category)}
    missing = [i for i in ids if i not in have]
    out: list[Finding] = []
    for cid in missing:
        out.append(Finding(
            "EXAMPLE_WITHOUT_ASSAY", "low", f"EXAMPLES, compound {{{{cmpd:{cid}}}}}",
            f"Compound {{{{cmpd:{cid}}}}} is exemplified without biological data.",
            f"No assay result for this compound ({len(missing)} of {len(ids)} examples lack data).",
            "Add the assay result, or state in the Examples that the compound was not tested.",
            {"n_missing": len(missing), "n_examples": len(ids)}, [cid]))
    return out


# =============================================================================== detector 8
def detect_activity_cliffs(inp: RedTeamInput, config: RedTeamConfig | None = None) -> list[Finding]:
    """Pairs of nearly identical examples with very different activity (``scope.cliffs``)."""
    cfg = config or RedTeamConfig()
    c1 = _markush_claim(inp)
    out: list[Finding] = []
    for c in list(inp.cliffs or [])[:cfg.max_cliffs]:
        where = ", ".join(f"{pos} = {_plain(a)} vs {_plain(b)}" for pos, (a, b) in c.changes.items())
        out.append(Finding(
            "ACTIVITY_CLIFF", "medium",
            f"claim {c1}; EXAMPLES, compounds {{{{cmpd:{c.strong}}}}} and {{{{cmpd:{c.weak}}}}}",
            f"Claim {c1} covers both compounds although a small change costs {c.fold:g}-fold activity; "
            "an examiner may object that the activity is not predictable across the claimed scope.",
            f"{{{{cmpd:{c.strong}}}}} and {{{{cmpd:{c.weak}}}}} are {c.similarity:.2f} similar (Tanimoto) and "
            f"differ {c.fold:g}-fold in activity"
            + (f"; they differ at {where}." if where else "."),
            ("Narrow the affected position to the groups that keep the activity, or discuss the difference in "
             "the description." if where else "Discuss the difference in the description."),
            {"similarity": c.similarity, "fold": c.fold}, [c.strong, c.weak] + list(c.changes)))
    return out


# =============================================================================== detector 9
def detect_known_scaffolds(inp: RedTeamInput) -> list[Finding]:
    """Example scaffolds that a patent-literature database already knows (``novelty``)."""
    rep = inp.novelty
    if rep is None or getattr(rep, "status", "ok") != "ok":
        return []
    known = [h for h in rep.hits if h.scaffold_known]
    if not known:
        return []
    ids = [h.compound_id for h in known]
    return [Finding(
        "KNOWN_SCAFFOLD", "low", f"claim {_markush_claim(inp)}",
        f"The core scaffold of {len(known)} of {len(rep.hits)} examples already occurs in {rep.database}.",
        "Compounds: " + ", ".join(f"{{{{cmpd:{i}}}}}" for i in ids[:10])
        + (" ..." if len(ids) > 10 else "") + f" ({DISCLAIMER_NOVELTY})",
        "Run a prior-art search on the core before filing and prepare novelty arguments for the substituents.",
        {"n_known": len(known), "n_examples": len(rep.hits)}, ids)]


# =============================================================================== run all
def run_redteam(inp: RedTeamInput, config: RedTeamConfig | None = None) -> RedTeamReport:
    """Run the detectors; findings sorted by severity, then detector order. Never raises on data."""
    cfg = config or RedTeamConfig()
    skipped: list[str] = []
    if inp.table is None:
        skipped += ["UNSUPPORTED_CLASS", "NARROW_SIZE_SUPPORT"]
    if inp.selected is None:
        skipped.append("BROADER_THAN_VARIANT")
    if inp.inactive is None:
        skipped.append("INACTIVE_IN_SCOPE")
    if inp.results is None:
        skipped.append("EXAMPLE_WITHOUT_ASSAY")
    if inp.cliffs is None:
        skipped.append("ACTIVITY_CLIFF")
    if inp.novelty is None or getattr(inp.novelty, "status", "ok") != "ok":
        skipped.append("KNOWN_SCAFFOLD")
    findings: list[Finding] = []
    issues: list[ValidationIssue] = []
    runs: list[tuple[str, Callable[[], list[Finding]]]] = [
        ("UNSUPPORTED_CLASS", lambda: detect_unsupported_classes(inp)),
        ("UNDEFINED_TERM", lambda: detect_undefined_terms(inp, cfg)),
        ("NARROW_SIZE_SUPPORT", lambda: detect_narrow_size_support(inp, cfg)),
        ("BROADER_THAN_VARIANT", lambda: detect_broader_than_variant(inp)),
        ("NOT_NARROWING", lambda: detect_not_narrowing(inp)),
        ("INACTIVE_IN_SCOPE", lambda: detect_inactive_in_scope(inp)),
        ("EXAMPLE_WITHOUT_ASSAY", lambda: detect_examples_without_assay(inp)),
        ("ACTIVITY_CLIFF", lambda: detect_activity_cliffs(inp, cfg)),
        ("KNOWN_SCAFFOLD", lambda: detect_known_scaffolds(inp)),
    ]
    for name, fn in runs:
        try:
            findings += fn()
        except Exception as exc:  # validators warn, they do not crash
            skipped.append(name)
            issues.append(_issue("warning", "REDTEAM_DETECTOR_FAILED", f"{name}: {type(exc).__name__}: {exc}"))
    order = list(DETECTORS)
    findings.sort(key=lambda f: (_SEVERITY_ORDER[f.severity], order.index(f.detector)))
    report = RedTeamReport(findings, sorted(set(skipped), key=order.index), issues)
    report.issues += to_issues(report)
    return report


def to_issues(report: RedTeamReport) -> list[ValidationIssue]:
    """Findings as ``ValidationIssue`` (code ``REDTEAM_<DETECTOR>``) for ``PatentDraft.issues``."""
    return [_issue(_SEVERITY_TO_ISSUE[f.severity], f"REDTEAM_{f.detector}", f"{f.location}: {f.objection}", f.refs)
            for f in report.findings]


# =============================================================================== LLM rephrasing (optional)
REPHRASE_SYSTEM = (
    "You are a patent examiner writing an office-action style objection. Rewrite the given objection in formal "
    "examiner style. Hard rules: do not add or remove facts, numbers, claim numbers, variables or references; "
    "keep every {{placeholder}} exactly as is; do not add new objections; do not cite case law or literature; "
    "one paragraph, no headings."
)


def rephrase(report: RedTeamReport, client: llm_mod.LLMClient | None = None) -> RedTeamReport:
    """Copy of the report where each finding may get ``rephrased`` text from the LLM. A reply is kept only if
    ``check_preserved`` finds no difference in numbers/placeholders/labels; otherwise the field stays None and a
    REDTEAM_REPHRASE_REJECTED info issue is added. The set of findings never changes."""
    out: list[Finding] = []
    issues = list(report.issues)
    for f in report.findings:
        original = f"{f.objection} {f.evidence}"
        try:
            text = llm_mod.complete_text(f"Objection ({f.title}), location {f.location}:\n{original}",
                                         system=REPHRASE_SYSTEM, client=client).strip()
        except Exception as exc:
            issues.append(_issue("info", "REDTEAM_REPHRASE_FAILED", f"{f.location}: {type(exc).__name__}"))
            out.append(replace(f))
            continue
        problems = check_preserved(original, text)
        if problems:
            issues.append(_issue("info", "REDTEAM_REPHRASE_REJECTED", f"{f.location}: {'; '.join(problems)[:200]}"))
            out.append(replace(f))
        else:
            out.append(replace(f, rephrased=text))
    return RedTeamReport(out, list(report.skipped), issues)


# =============================================================================== output
def _fmt(text: str, render: Callable[[str], str] | None) -> str:
    return render(text) if render else text


def to_markdown(report: RedTeamReport, *, render: Callable[[str], str] | None = None) -> str:
    """Markdown report grouped by severity. ``render`` substitutes placeholders (e.g. registry numbering)."""
    c = report.counts()
    lines = ["# Examiner Objections (automated pre-examination)", "", f"_{DISCLAIMER}_", "",
             f"Findings: {len(report.findings)} (high {c['high']}, medium {c['medium']}, low {c['low']}).", ""]
    if report.skipped:
        lines += [f"Not checked (input missing): {', '.join(report.skipped)}.", ""]
    for sev in ("high", "medium", "low"):
        group = [f for f in report.findings if f.severity == sev]
        if not group:
            continue
        lines += [f"## Severity: {sev}", ""]
        for i, f in enumerate(group, 1):
            lines += [
                f"### {sev[0].upper()}{i}. {f.title}", "",
                f"- **Location:** {_fmt(f.location, render)}",
                f"- **Objection:** {_fmt(f.rephrased or f.objection, render)}",
                f"- **Evidence:** {_fmt(f.evidence, render)}",
                f"- **Suggested fix:** {_fmt(f.suggestion, render)}", "",
            ]
    if not report.findings:
        lines += ["No objections found by the automated detectors.", ""]
    return "\n".join(lines).rstrip() + "\n"


def add_docx_section(doc: Any, report: RedTeamReport, *, render: Callable[[str], str] | None = None,
                     heading_level: int = 1) -> None:
    """Append the report to an open python-docx ``Document`` (an appendix: heading, disclaimer, one table per
    severity with Location / Objection / Evidence / Suggested fix)."""
    doc.add_heading("Examiner Objections (drafting aid)", level=heading_level)
    p = doc.add_paragraph()
    p.add_run(DISCLAIMER).italic = True
    c = report.counts()
    doc.add_paragraph(f"Findings: {len(report.findings)} (high {c['high']}, medium {c['medium']}, low {c['low']}).")
    if report.skipped:
        doc.add_paragraph(f"Not checked (input missing): {', '.join(report.skipped)}.")
    for sev in ("high", "medium", "low"):
        group = [f for f in report.findings if f.severity == sev]
        if not group:
            continue
        doc.add_heading(f"Severity: {sev}", level=heading_level + 1)
        table = doc.add_table(rows=1, cols=5)
        try:
            table.style = "Table Grid"
        except Exception:  # pragma: no cover - style missing in a custom template
            pass
        for cell, h in zip(table.rows[0].cells, ("Check", "Location", "Objection", "Evidence", "Suggested fix")):
            cell.text = ""
            cell.paragraphs[0].add_run(h).bold = True
        for f in group:
            row = table.add_row().cells
            vals = (f.title, f.location, f.rephrased or f.objection, f.evidence, f.suggestion)
            for cell, v in zip(row, vals):
                cell.text = _fmt(v, render)


def write_docx(report: RedTeamReport, path: Any, *, render: Callable[[str], str] | None = None) -> Any:
    """Standalone DOCX with only the report. Returns the path."""
    from docx import Document

    doc = Document()
    add_docx_section(doc, report, render=render)
    doc.save(str(path))
    return path
