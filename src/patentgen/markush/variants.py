"""Markush variants (task B2-3): NARROW / MEDIUM / BROAD specifications from one R-group table.

Everything that decides what a variant covers is deterministic code (RDKit, pandas, the rules file).
The LLM is optional and only *proposes* wider classes for MEDIUM; every proposal is checked by
:func:`patentgen.markush.core.covers` on all input compounds and against the BROAD variant, and is
rejected if it loses coverage, leaves BROAD or names an unknown variable/class type. The summary
text is generated from a fixed template (no LLM).

Variants
--------
* NARROW: at every R position exactly the observed groups (hydrogen class + one literal per group).
* MEDIUM: observed groups generalized to classes by ``rules.medium`` (size buckets such as
  methyl + ethyl -> C1-4 alkyl; F + Cl -> halo). Only at positions that vary in the examples.
* BROAD: patent-style wide classes from ``rules.broad`` (optionally substituted C1-6 alkyl,
  C3-8 cycloalkyl, 5-10 membered heteroaryl, ...). Only at positions that vary in the examples.

A position *varies* when at least ``rules.min_distinct_groups_to_vary`` distinct groups occur in
the examples (hydrogen counts as a group). Non-varying positions are identical in all variants.

Metrics per variant: coverage of the input compounds (must be 100 %), estimated number of
theoretically covered compounds, share of classes with at least one supporting example, the list of
classes without example (weakly supported) and a class-level nesting check narrow <= medium <= broad.

The compound-count estimate is an order-of-magnitude upper bound: classes that can be enumerated
exactly are counted exactly (RDKit enumeration for alkyl), all others get a heuristic weight from the
rules file; classes of one variable are assumed disjoint and variables independent.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field, ValidationError, field_validator
from rdkit import Chem

from patentgen import llm as llm_mod
from patentgen.markush import core as mk
from patentgen.models import ValidationIssue

_RULES_FILE = "variants_rules.json"
VARIANT_NAMES = ("narrow", "medium", "broad")
_UNIT_TYPES = frozenset({"hydrogen", "hydroxy", "oxo", "thioxo", "cyano", "nitro"})
# class types that classify_group can return and that an LLM proposal may use ('literal' is code-only)
KNOWN_TYPES = frozenset(
    {
        "hydrogen", "halo", "hydroxy", "oxo", "thioxo", "cyano", "nitro", "amino", "alkoxy", "aryloxy",
        "sulfanyl", "sulfonyl", "carboxy", "carbamoyl", "acyl", "alkyl", "haloalkyl", "heteroalkyl",
        "alkenyl", "alkynyl", "cycloalkyl", "heterocycloalkyl", "aryl", "heteroaryl", "arylalkyl",
        "heteroarylalkyl", "cycloalkylalkyl", "heterocycloalkylalkyl",
    }
)
_R_COLUMN = re.compile(r"R\d+")


def _issue(severity: str, code: str, message: str, refs: Sequence[str] = ()) -> ValidationIssue:
    return ValidationIssue(severity=severity, code=code, message=message, refs=list(refs))  # type: ignore[arg-type]


# =============================================================================== rules (config file)
class _Rules(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class ClassSpec(_Rules):
    """A substituent class written in the rules file (same meaning as ``markush.core.SubstituentClass``);
    ``wording`` is the patent-style text used in the glossary of the BROAD variant."""

    type: str
    min_c: int = Field(default=0, ge=0)
    max_c: int | None = Field(default=None, ge=0)
    optionally_substituted: bool = False
    smarts: str | None = None
    wording: str | None = None

    @field_validator("smarts")
    @classmethod
    def _smarts_valid(cls, v: str | None) -> str | None:
        if v is not None and Chem.MolFromSmarts(v) is None:
            raise ValueError(f"invalid SMARTS {v!r}")
        return v


class SizeRule(_Rules):
    """Carbon-count generalization of one class type: lower bound ``min_c`` and the allowed upper
    bounds (buckets); the smallest bucket that is >= the largest observed size is used."""

    min_c: int = Field(ge=0)
    upper_buckets: list[int]


class MediumRules(_Rules):
    min_distinct_groups_to_generalize: int = Field(default=2, ge=1)
    size_rules: dict[str, SizeRule] = Field(default_factory=dict)


class BroadRules(_Rules):
    classes: dict[str, ClassSpec] = Field(default_factory=dict)  # observed type -> wide class
    companions: dict[str, list[ClassSpec]] = Field(default_factory=dict)  # observed type -> extra classes


class EstimateRules(_Rules):
    note: str = ""
    open_class_unit: int = Field(default=10, ge=1)
    span_cap: int = Field(default=10, ge=1)
    substitution_factor: int = Field(default=10, ge=1)
    max_alkyl_carbons: int = Field(default=8, ge=1, le=12)


class VariantRules(_Rules):
    version: int = 1
    note: str = ""
    min_distinct_groups_to_vary: int = Field(default=2, ge=1)
    ring_smarts: dict[str, str] = Field(default_factory=dict)  # ring type -> ring-size restriction
    medium: MediumRules = Field(default_factory=MediumRules)
    broad: BroadRules = Field(default_factory=BroadRules)
    estimate: EstimateRules = Field(default_factory=EstimateRules)

    @field_validator("ring_smarts")
    @classmethod
    def _ring_smarts_valid(cls, v: dict[str, str]) -> dict[str, str]:
        for typ, sma in v.items():
            if Chem.MolFromSmarts(sma) is None:
                raise ValueError(f"ring_smarts[{typ!r}] is not valid SMARTS: {sma!r}")
        return v


def default_rules_path() -> Path:
    """Path of the rules file shipped with the package."""
    return Path(__file__).parent / "config" / _RULES_FILE


def load_rules(path: str | Path | None = None) -> VariantRules:
    """Load and validate a rules file (default: the shipped one). Raises ValueError/OSError."""
    p = Path(path) if path is not None else default_rules_path()
    return VariantRules.model_validate(json.loads(p.read_text(encoding="utf-8")))


# =============================================================================== R-group table
@dataclass
class RGroupTable:
    """One R-group table: ``frame`` has the compound id as index, a ``smiles`` column (standardized
    compound) and one column per position ``R<n>`` with the fragment SMILES (``'C[*:1]'``,
    ``'[H][*:2]'``)."""

    core_smarts: str
    frame: pd.DataFrame
    closures: list[mk.Closure] = field(default_factory=list)
    issues: list[ValidationIssue] = field(default_factory=list)

    @property
    def positions(self) -> list[str]:
        return sorted((c for c in self.frame.columns if _R_COLUMN.fullmatch(str(c))), key=lambda s: int(s[1:]))


def table_from_frame(core_smarts: str, frame: pd.DataFrame, closures: Sequence[mk.Closure] = ()) -> RGroupTable:
    """Validate a hand-made R-group table. Raises ValueError (empty, no ``smiles`` column, no R column,
    duplicate compound ids)."""
    if len(frame) == 0:
        raise ValueError("the R-group table is empty")
    if "smiles" not in frame.columns:
        raise ValueError("the R-group table needs a 'smiles' column")
    if not any(_R_COLUMN.fullmatch(str(c)) for c in frame.columns):
        raise ValueError("the R-group table needs at least one column named R<n>")
    if frame.index.has_duplicates:
        raise ValueError("compound ids (index) of the R-group table must be unique")
    return RGroupTable(core_smarts, frame.copy(), [c.model_copy(deep=True) for c in closures])


def table_from_decomposition(decomp: mk.DecompositionResult) -> RGroupTable:
    """R-group table from :func:`patentgen.markush.core.decompose` / ``build_markush(...).decomposition``.
    Compounds that did not match the core are not in the table (a warning is added to ``issues``)."""
    data = {"smiles": [r.smiles for r in decomp.rows]}
    for pos in decomp.positions:
        data[pos] = [r.groups[pos] for r in decomp.rows]
    frame = pd.DataFrame(data, index=[r.compound_id for r in decomp.rows])
    closures = [
        mk.Closure(variables=list(key), ring_sizes=sorted(sizes), description=f"{' and '.join(key)} together form a ring")
        for key, sizes in sorted(decomp.closures.items())
    ]
    table = table_from_frame(decomp.core_smarts, frame, closures)
    table.issues = list(decomp.issues) + [
        _issue("warning", "COMPOUND_NOT_IN_TABLE", f"compound {cid} did not match the core and is not covered by the variants", [cid])
        for cid in decomp.unmatched
    ]
    return table


def group_key(fragment: str) -> str:
    """Canonical SMILES of a fragment without atom-map numbers: identical groups give identical keys."""
    mol = mk._smiles_keep_h(fragment)
    return fragment if mol is None else mk._canon(mol)


@dataclass
class Obs:
    """One observed group at one position."""

    compound_id: str
    fragment: str
    key: str
    cls: mk.SubstituentClass
    mol: Chem.Mol


def observations(frame: pd.DataFrame, position: str, issues: list[ValidationIssue]) -> list[Obs]:
    """Observed groups of one column; missing or unparsable cells are skipped with a warning."""
    out: list[Obs] = []
    for cid, frag in frame[position].items():
        if not isinstance(frag, str) or not frag.strip():
            issues.append(_issue("warning", "MISSING_GROUP", f"{position}: no group given for compound {cid}", [str(cid)]))
            continue
        try:
            cls = mk.classify_group(frag)
        except ValueError as exc:
            issues.append(_issue("warning", "GROUP_UNPARSABLE", f"{position}: compound {cid}: {exc}", [str(cid)]))
            continue
        mol = mk._smiles_keep_h(frag)
        assert mol is not None  # classify_group parsed it
        out.append(Obs(str(cid), frag, group_key(frag), cls, mol))
    return out


# =============================================================================== class helpers
def _class_key(c: mk.SubstituentClass) -> tuple[Any, ...]:
    return (c.type, c.min_c, c.max_c, c.optionally_substituted, c.smarts)


def _sort_key(c: mk.SubstituentClass) -> tuple[Any, ...]:
    order = {"hydrogen": 0, "halo": 1}
    return (order.get(c.type, 2), c.type, c.min_c, c.smarts or "")


def class_subsumes(outer: mk.SubstituentClass, inner: mk.SubstituentClass) -> bool:
    """Is every group of class ``inner`` also accepted by class ``outer``? (conservative: a class that
    cannot be proven inside ``outer`` gives False.)

    A literal ``inner`` is one concrete group and is judged with the real acceptance test of
    ``markush.core``. For two typed classes: same type (or ``outer`` optionally substituted alkyl
    containing haloalkyl, as in ``core``), size range inside, substitution flag not wider, and an
    ``outer`` SMARTS restriction must be identical to the ``inner`` one."""
    if inner.type in ("literal", "other"):
        if not inner.smarts:
            return False
        mol = mk._smiles_keep_h(inner.smarts)
        if mol is None:
            return False
        try:
            cls = mk.classify_group(mol)
        except ValueError:
            return False
        return mk._class_accepts(outer, cls, mol)
    if outer.type in ("literal", "other"):
        return False
    if not (inner.type == outer.type or (outer.optionally_substituted and inner.type in mk._SUBSUMES.get(outer.type, frozenset()))):
        return False
    if inner.min_c < outer.min_c:
        return False
    if outer.max_c is not None and (inner.max_c is None or inner.max_c > outer.max_c):
        return False
    if inner.optionally_substituted and not outer.optionally_substituted:
        return False
    return outer.smarts is None or inner.smarts == outer.smarts


def ring_smarts_for(
    typ: str, obs: Sequence[Obs], rules: VariantRules, variable: str, issues: list[ValidationIssue],
    explicit: str | None = None,
) -> str | None:
    """Ring-size restriction (SMARTS) for a ring class of type ``typ``, or None when none is configured
    or when an observed group violates it (then it is dropped with a RING_RESTRICTION_DROPPED warning)."""
    sma = explicit or rules.ring_smarts.get(typ)
    if not sma:
        return None
    query = Chem.MolFromSmarts(sma)
    assert query is not None  # validated with the rules
    bad = [o.compound_id for o in obs if not o.mol.HasSubstructMatch(query)]
    if bad:
        issues.append(_issue(
            "warning", "RING_RESTRICTION_DROPPED",
            f"{variable}: observed {typ} group(s) of {', '.join(bad[:5])} violate the ring-size restriction; it is not applied", bad[:5],
        ))
        return None
    return sma


def _medium_class(typ: str, items: Sequence[Obs], rules: VariantRules, variable: str, issues: list[ValidationIssue]) -> mk.SubstituentClass:
    lo = min(o.cls.min_c for o in items)
    hi = max((o.cls.max_c or 0) for o in items)
    rule = rules.medium.size_rules.get(typ)
    if rule is not None and len({o.key for o in items}) >= rules.medium.min_distinct_groups_to_generalize:
        lo = min(lo, rule.min_c) if typ not in mk._NO_SIZE_TYPES else lo
        hi = next((b for b in sorted(rule.upper_buckets) if b >= hi), hi)
    return mk.SubstituentClass(
        type=typ, min_c=lo, max_c=hi, optionally_substituted=any(o.cls.optionally_substituted for o in items),
        smarts=ring_smarts_for(typ, items, rules, variable, issues),
    )


def _split(obs: Sequence[Obs]) -> tuple[dict[str, list[Obs]], dict[str, Obs]]:
    """(typed observations by class type, literal observations by group key); closures are dropped."""
    typed: dict[str, list[Obs]] = {}
    literals: dict[str, Obs] = {}
    for o in obs:
        if o.cls.type == "closure":
            continue
        if o.cls.type == "other":
            literals.setdefault(o.key, o)
        else:
            typed.setdefault(o.cls.type, []).append(o)
    return typed, literals


def _literal(key: str) -> mk.SubstituentClass:
    return mk.SubstituentClass(type="literal", smarts=key)


def _narrow_classes(obs: Sequence[Obs]) -> list[mk.SubstituentClass]:
    keys: dict[str, Obs] = {}
    for o in obs:
        if o.cls.type != "closure":
            keys.setdefault(o.key, o)
    out = [mk.SubstituentClass(type="hydrogen", min_c=0, max_c=0)] if any(o.cls.type == "hydrogen" for o in keys.values()) else []
    out += [_literal(k) for k, o in sorted(keys.items()) if o.cls.type != "hydrogen"]
    return out


def _medium_classes(obs: Sequence[Obs], rules: VariantRules, variable: str, issues: list[ValidationIssue]) -> list[mk.SubstituentClass]:
    typed, literals = _split(obs)
    out = [_medium_class(t, items, rules, variable, issues) for t, items in typed.items()]
    out += [_literal(k) for k in literals]
    return sorted(out, key=_sort_key)


def _broad_classes(
    obs: Sequence[Obs], rules: VariantRules, variable: str, issues: list[ValidationIssue]
) -> list[tuple[mk.SubstituentClass, str | None]]:
    """BROAD classes with their patent-style wording (None = use the class label)."""
    typed, literals = _split(obs)
    targets: dict[str, tuple[ClassSpec, list[Obs]]] = {}
    out: dict[tuple[Any, ...], tuple[mk.SubstituentClass, str | None]] = {}

    def put(cls: mk.SubstituentClass, wording: str | None) -> None:
        out.setdefault(_class_key(cls), (cls, wording))

    for typ, items in typed.items():
        spec = rules.broad.classes.get(typ)
        if spec is None:
            put(_medium_class(typ, items, rules, variable, issues), None)
        else:
            targets.setdefault(spec.type + "|" + json.dumps(spec.model_dump(), sort_keys=True), (spec, []))[1].extend(items)
        for extra in rules.broad.companions.get(typ, []):
            put(mk.SubstituentClass(type=extra.type, min_c=extra.min_c, max_c=extra.max_c,
                                    optionally_substituted=extra.optionally_substituted, smarts=extra.smarts), extra.wording)
    for spec, items in targets.values():
        lo = min([spec.min_c] + [o.cls.min_c for o in items])
        hi = None if spec.max_c is None else max([spec.max_c] + [(o.cls.max_c or 0) for o in items])
        if (lo, hi) != (spec.min_c, spec.max_c):
            issues.append(_issue("info", "BROAD_CLASS_EXTENDED", f"{variable}: broad {spec.type} class widened to the observed size range"))
        put(mk.SubstituentClass(
            type=spec.type, min_c=lo, max_c=hi,
            optionally_substituted=spec.optionally_substituted or any(o.cls.optionally_substituted for o in items),
            smarts=ring_smarts_for(spec.type, items, rules, variable, issues, explicit=spec.smarts),
        ), spec.wording)
    for k in literals:
        put(_literal(k), None)
    return sorted(out.values(), key=lambda cw: _sort_key(cw[0]))


# =============================================================================== building the variants
def _variable(pos: str, allowed: list[mk.SubstituentClass]) -> mk.Variable:
    ring = bool(allowed) and all(c.type in mk._RING_TYPES for c in allowed)
    return mk.Variable(name=pos, kind="ring" if ring else "substituent", allowed=allowed, position=int(pos[1:]))


def _build(table: RGroupTable, rules: VariantRules, mode: str) -> tuple[mk.MarkushSpec, list[ValidationIssue]]:
    issues: list[ValidationIssue] = []
    variables: dict[str, mk.Variable] = {}
    glossary: dict[str, str] = {}
    for pos in table.positions:
        obs = observations(table.frame, pos, issues)
        distinct = len({o.key for o in obs if o.cls.type != "closure"})
        wording: list[str] | None = None
        if mode == "narrow" or distinct < rules.min_distinct_groups_to_vary:
            allowed = _narrow_classes(obs)
        elif mode == "medium":
            allowed = _medium_classes(obs, rules, pos, issues)
        else:
            pairs = _broad_classes(obs, rules, pos, issues)
            allowed = [c for c, _ in pairs]
            wording = [w or c.label for c, w in pairs]
        variables[pos] = _variable(pos, allowed)
        glossary[pos] = "; ".join(wording if wording is not None else [(c.smarts or c.label) if c.type == "literal" else c.label for c in allowed])
    spec = mk.MarkushSpec(
        core_smarts=table.core_smarts, variables=variables,
        closures=[c.model_copy(deep=True) for c in table.closures], glossary=glossary,
    )
    return spec, issues


def build_narrow(table: RGroupTable) -> mk.MarkushSpec:
    """NARROW variant: only the observed groups (hydrogen class + one literal per distinct group)."""
    return _build(table, VariantRules(), "narrow")[0]


def build_medium(table: RGroupTable, rules: VariantRules | None = None) -> tuple[mk.MarkushSpec, list[ValidationIssue]]:
    """MEDIUM variant (observed groups generalized to classes by ``rules.medium``) and its issues."""
    return _build(table, rules or load_rules(), "medium")


def build_broad(table: RGroupTable, rules: VariantRules | None = None) -> tuple[mk.MarkushSpec, list[ValidationIssue]]:
    """BROAD variant (patent-style wide classes from ``rules.broad`` at varying positions) and its issues."""
    return _build(table, rules or load_rules(), "broad")


# =============================================================================== size estimate
def alkyl_radical_counts(max_carbons: int) -> list[int]:
    """Numbers of distinct acyclic saturated alkyl groups with 1..max_carbons carbons (RDKit enumeration)."""
    if max_carbons < 1:
        raise ValueError("max_carbons must be >= 1")
    layer = {"*C"}
    counts = [1]
    for _ in range(2, max_carbons + 1):
        nxt: set[str] = set()
        for smi in layer:
            mol = Chem.MolFromSmiles(smi)
            for atom in mol.GetAtoms():
                if atom.GetAtomicNum() == 6 and atom.GetDegree() < 4:
                    rw = Chem.RWMol(mol)
                    new = rw.AddAtom(Chem.Atom(6))
                    rw.AddBond(atom.GetIdx(), new, Chem.BondType.SINGLE)
                    grown = rw.GetMol()
                    Chem.SanitizeMol(grown)
                    nxt.add(Chem.MolToSmiles(grown))
        layer = nxt
        counts.append(len(layer))
    return counts


def count_alkyl_radicals(n_carbons: int) -> int:
    """Number of distinct acyclic saturated alkyl groups with exactly ``n_carbons`` carbons."""
    return alkyl_radical_counts(n_carbons)[-1]


def estimate_class_size(cls: mk.SubstituentClass, rules: VariantRules, *, alkyl_counts: list[int] | None = None) -> tuple[int, bool]:
    """Estimated number of groups in a class as ``(count, is_open)``.

    Exact (``is_open=False``): hydrogen, hydroxy, oxo, thioxo, cyano, nitro, literal (1 each), halo
    (number of halogens known to ``core``), unsubstituted alkyl/alkoxy up to ``max_alkyl_carbons``
    (RDKit enumeration), unsubstituted cycloalkyl without ring restriction (one monocycle per size).
    Everything else is *open*: ``open_class_unit * carbon sizes (<= span_cap) * substitution_factor
    if optionally substituted`` -- a heuristic weight that grows with the breadth of the class."""
    est = rules.estimate
    if cls.type in ("literal", "other") or cls.type in _UNIT_TYPES:
        return 1, False
    if cls.type == "halo":
        return len(mk._HALOGENS), False
    exact = not cls.optionally_substituted and not cls.smarts and cls.max_c is not None
    if cls.type in ("alkyl", "alkoxy") and exact and cls.max_c is not None and cls.max_c <= est.max_alkyl_carbons:
        counts = alkyl_counts if alkyl_counts is not None and len(alkyl_counts) >= cls.max_c else alkyl_radical_counts(max(cls.max_c, 1))
        return sum(counts[max(cls.min_c, 1) - 1: cls.max_c]), False
    if cls.type == "cycloalkyl" and exact and cls.max_c is not None:
        return max(0, cls.max_c - max(cls.min_c, 3) + 1), False
    span = est.span_cap if cls.max_c is None else min(cls.max_c - cls.min_c + 1, est.span_cap)
    return est.open_class_unit * max(span, 1) * (est.substitution_factor if cls.optionally_substituted else 1), True


def estimate_spec_size(spec: mk.MarkushSpec, rules: VariantRules) -> tuple[int, int]:
    """``(estimated number of covered compounds, number of open classes)`` of a specification: the
    product over variables of the summed class estimates (classes assumed disjoint, variables
    independent, ring closures and chemical feasibility ignored: an upper bound)."""
    counts = alkyl_radical_counts(rules.estimate.max_alkyl_carbons)
    total, n_open = 1, 0
    for var in spec.variables.values():
        if var.kind in ("atom", "index"):
            continue
        s = 0
        for c in var.allowed:
            n, is_open = estimate_class_size(c, rules, alkyl_counts=counts)
            s += n
            n_open += int(is_open)
        total *= max(s, 1)
    return total, n_open


def check_estimate_order(estimates: dict[str, int]) -> list[ValidationIssue]:
    """Warnings when the estimate of a narrower variant exceeds that of a wider one."""
    out: list[ValidationIssue] = []
    for a, b in zip(VARIANT_NAMES, VARIANT_NAMES[1:]):
        if a in estimates and b in estimates and estimates[a] > estimates[b]:
            out.append(_issue("warning", "ESTIMATE_NOT_MONOTONE", f"estimated size of {a} ({estimates[a]}) exceeds that of {b} ({estimates[b]})"))
    return out


# =============================================================================== metrics
@dataclass
class ClassSupport:
    variant: str
    variable: str
    label: str
    n_examples: int
    compound_ids: list[str]
    weak: bool


@dataclass
class VariantMetrics:
    name: str
    n_input: int
    n_covered: int
    coverage: float
    uncovered: dict[str, list[str]]  # compound id -> reasons from covers()
    est_compounds: int
    est_open_classes: int
    example_density: float  # input compounds / estimated covered compounds
    n_classes: int
    n_supported: int
    support_share: float
    weak_classes: list[str]  # 'R1: C1-2 alkoxy'
    class_support: list[ClassSupport]
    issues: list[ValidationIssue]


def evaluate_variant(name: str, spec: mk.MarkushSpec, table: RGroupTable, rules: VariantRules) -> VariantMetrics:
    """Metrics of one specification against the table's compounds. Never raises for bad data:
    a coverage loss gives an ``error`` issue COVERAGE_LOSS."""
    issues: list[ValidationIssue] = []
    uncovered: dict[str, list[str]] = {}
    for cid, smi in table.frame["smiles"].items():
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            uncovered[str(cid)] = ["compound SMILES cannot be parsed"]
            continue
        ok, reasons = mk.covers(spec, mol, str(cid))
        if not ok:
            uncovered[str(cid)] = reasons
    n_input = len(table.frame)
    n_cov = n_input - len(uncovered)
    if uncovered:
        issues.append(_issue("error", "COVERAGE_LOSS", f"{name}: {len(uncovered)} of {n_input} input compounds are not covered", sorted(uncovered)[:20]))

    rows: list[ClassSupport] = []
    for vname, var in spec.variables.items():
        if vname not in table.frame.columns or var.kind in ("atom", "index"):
            continue
        obs = [o for o in observations(table.frame, vname, []) if o.cls.type != "closure"]
        for c in var.allowed:
            ids = [o.compound_id for o in obs if mk._class_accepts(c, o.cls, o.mol)]
            rows.append(ClassSupport(name, vname, c.label, len(ids), ids, not ids))
    weak = [f"{r.variable}: {r.label}" for r in rows if r.weak]
    est, n_open = estimate_spec_size(spec, rules)
    n_classes = len(rows)
    return VariantMetrics(
        name=name, n_input=n_input, n_covered=n_cov, coverage=(n_cov / n_input if n_input else 0.0), uncovered=uncovered,
        est_compounds=est, est_open_classes=n_open, example_density=(n_input / est if est else 0.0), n_classes=n_classes, n_supported=n_classes - len(weak),
        support_share=((n_classes - len(weak)) / n_classes if n_classes else 1.0), weak_classes=weak,
        class_support=rows, issues=issues,
    )


# =============================================================================== nesting
@dataclass
class NestingReport:
    narrow_in_medium: bool
    medium_in_broad: bool
    violations: list[str] = field(default_factory=list)

    @property
    def ok(self) -> bool:
        return self.narrow_in_medium and self.medium_in_broad


def _contained(inner: mk.MarkushSpec, outer: mk.MarkushSpec, inner_name: str, outer_name: str) -> list[str]:
    head = f"{inner_name} not in {outer_name}: "
    out: list[str] = []
    if inner.core_smarts != outer.core_smarts:
        out.append(head + "core SMARTS differs")
    if set(inner.variables) != set(outer.variables):
        out.append(head + "different variables")
    for ic in inner.closures:
        oc = next((c for c in outer.closures if sorted(c.variables) == sorted(ic.variables)), None)
        if oc is None or (oc.ring_sizes and not set(ic.ring_sizes or [0]) <= set(oc.ring_sizes)):
            out.append(head + f"ring closure {' and '.join(ic.variables)} is not allowed")
    for name, var in inner.variables.items():
        if name not in outer.variables or var.kind in ("atom", "index"):
            continue
        for c in var.allowed:
            if not any(class_subsumes(o, c) for o in outer.variables[name].allowed):
                out.append(head + f"{name} ({c.label})")
    return out


def check_nesting(narrow: mk.MarkushSpec, medium: mk.MarkushSpec, broad: mk.MarkushSpec) -> NestingReport:
    """Class-level check narrow <= medium <= broad (conservative: every class of the inner variant must
    lie inside one class of the outer variant at the same variable; same core and ring closures)."""
    v1 = _contained(narrow, medium, "narrow", "medium")
    v2 = _contained(medium, broad, "medium", "broad")
    return NestingReport(not v1, not v2, v1 + v2)


# =============================================================================== LLM proposals (optional)
class Proposal(BaseModel):
    """One class proposed by the LLM for a variable of the MEDIUM variant."""

    model_config = ConfigDict(extra="ignore")
    variable: str
    type: str
    min_c: int = 0
    max_c: int | None = None
    optionally_substituted: bool = False
    replaces: list[str] = Field(default_factory=list)  # labels of existing classes it replaces
    rationale: str = ""


class GeneralizationProposals(BaseModel):
    proposals: list[Proposal] = Field(default_factory=list)


@dataclass
class ProposalOutcome:
    variable: str
    label: str
    accepted: bool
    reason: str


_SYSTEM = (
    "You help to draft the Markush formula of a patent application. Return only JSON that matches the schema. "
    "For each variable you may propose one wider substituent class (type, carbon range, optionally_substituted) "
    "and list the labels of existing classes it replaces. You only propose: a program checks every proposal "
    "against the real compounds and rejects it if any example would no longer be covered. Do not invent compounds."
)


def _prompt(table: RGroupTable, medium: mk.MarkushSpec) -> str:
    lines = ["Variables of the Markush formula with the observed groups (SMILES, number of examples) and the current classes:"]
    for pos in table.positions:
        obs = [o for o in observations(table.frame, pos, []) if o.cls.type != "closure"]
        count: dict[str, int] = {}
        for o in obs:
            count[o.key] = count.get(o.key, 0) + 1
        groups = ", ".join(f"{k} x{n}" for k, n in sorted(count.items()))
        classes = "; ".join(c.label for c in medium.variables[pos].allowed)
        lines.append(f"{pos}: observed: {groups}\n    current classes: {classes}")
    lines.append(f"Allowed class types: {', '.join(sorted(KNOWN_TYPES))}.")
    return "\n".join(lines)


def propose_generalizations(table: RGroupTable, medium: mk.MarkushSpec, client: llm_mod.LLMClient | None = None) -> list[Proposal]:
    """Ask the LLM (through ``llm.complete_json``) for wider classes. Only structured data (variables,
    observed fragments, class labels) is sent. Raises ``llm.LLMError``; proposals are NOT trusted:
    pass them to :func:`apply_proposals`."""
    result = llm_mod.complete_json(_prompt(table, medium), GeneralizationProposals, _SYSTEM, client=client)
    return list(result.proposals)


def apply_proposals(
    table: RGroupTable, medium: mk.MarkushSpec, broad: mk.MarkushSpec, proposals: Sequence[Proposal]
) -> tuple[mk.MarkushSpec, list[ProposalOutcome]]:
    """Verify proposals one by one and apply the acceptable ones to a copy of ``medium``.

    A proposal is rejected when: the variable or class type is unknown, the class is invalid, it is not
    inside a class of the same variable of ``broad``, a class listed in ``replaces`` does not exist,
    it is already covered by an existing class, or -- checked with ``covers()`` on every input
    compound -- the resulting specification would lose coverage. Accepted classes also remove the
    existing classes they subsume."""
    spec = medium.model_copy(deep=True)
    outcomes: list[ProposalOutcome] = []
    for p in proposals:
        def reject(reason: str, label: str = f"{p.type}") -> None:
            outcomes.append(ProposalOutcome(p.variable, label, False, reason))

        if p.variable not in spec.variables:
            reject(f"unknown variable {p.variable}")
            continue
        if p.type not in KNOWN_TYPES:
            reject(f"unknown class type {p.type!r}")
            continue
        try:
            cls = mk.SubstituentClass(type=p.type, min_c=p.min_c, max_c=p.max_c, optionally_substituted=p.optionally_substituted)
        except ValidationError as exc:
            reject(f"invalid class: {exc.errors()[0]['msg']}")
            continue
        label = cls.label
        var = spec.variables[p.variable]
        if not any(class_subsumes(b, cls) for b in broad.variables[p.variable].allowed):
            reject(f"class {label} exceeds the broad variant at {p.variable}", label)
            continue
        current = [c.label for c in var.allowed]
        missing = [r for r in p.replaces if r not in current]
        if missing:
            reject(f"no such class at {p.variable}: {', '.join(missing)}", label)
            continue
        if any(class_subsumes(a, cls) for a in var.allowed if a.label not in p.replaces):
            reject(f"already covered by an existing class of {p.variable}", label)
            continue
        kept = [a for a in var.allowed if a.label not in p.replaces and not class_subsumes(cls, a)]
        candidate = spec.model_copy(deep=True)
        candidate.variables[p.variable].allowed = sorted(kept + [cls], key=_sort_key)
        lost = [
            str(cid) for cid, smi in table.frame["smiles"].items()
            if not mk.covers(candidate, Chem.MolFromSmiles(smi), str(cid))[0]
        ]
        if lost:
            reject(f"would lose coverage of {len(lost)} compound(s): {', '.join(lost[:5])}", label)
            continue
        candidate.glossary[p.variable] = "; ".join(c.label for c in candidate.variables[p.variable].allowed)
        spec = candidate
        outcomes.append(ProposalOutcome(p.variable, label, True, p.rationale or "verified: all examples covered, inside the broad variant"))
    return spec, outcomes


# =============================================================================== comparison + summary
def comparison_table(metrics: dict[str, VariantMetrics], nesting: NestingReport) -> pd.DataFrame:
    """One row per variant (narrow, medium, broad) with the metrics side by side."""
    base = metrics["narrow"].est_compounds if "narrow" in metrics else 0
    nested = {"narrow": nesting.narrow_in_medium, "medium": nesting.medium_in_broad, "broad": None}
    rows = []
    for name in VARIANT_NAMES:
        m = metrics[name]
        rows.append({
            "variant": name, "n_input": m.n_input, "n_covered": m.n_covered, "coverage": m.coverage,
            "est_covered_compounds": m.est_compounds,
            "breadth_vs_narrow": (m.est_compounds / base if base else float("nan")),
            "est_open_classes": m.est_open_classes, "example_density": m.example_density, "n_classes": m.n_classes, "n_supported_classes": m.n_supported,
            "support_share": m.support_share, "n_weak_classes": len(m.weak_classes),
            "weak_classes": "; ".join(m.weak_classes), "nested_in_next": nested[name],
        })
    return pd.DataFrame(rows).set_index("variant")


def support_table(metrics: dict[str, VariantMetrics]) -> pd.DataFrame:
    """One row per (variant, variable, class) with the number of supporting examples."""
    rows = [
        {"variant": cs.variant, "variable": cs.variable, "class": cs.label, "n_examples": cs.n_examples,
         "compound_ids": ", ".join(cs.compound_ids), "weak": cs.weak}
        for name in VARIANT_NAMES for cs in metrics[name].class_support
    ]
    return pd.DataFrame(rows, columns=["variant", "variable", "class", "n_examples", "compound_ids", "weak"])


def _fmt(n: float) -> str:
    return f"{n:,.0f}" if n < 10_000_000 else f"{n:.1e}"


def _fmt_share(x: float) -> str:
    """Share (0..1) as a percentage with two significant digits."""
    return f"{x * 100:.2g}%"


def summarize_tradeoff(metrics: dict[str, VariantMetrics], nesting: NestingReport) -> str:
    """Plain-language summary of breadth versus support, from a fixed template (no LLM)."""
    n = metrics["narrow"].n_input
    base = max(metrics["narrow"].est_compounds, 1)
    desc = {"narrow": "only the groups seen in the examples", "medium": "the observed groups generalized to classes",
            "broad": "patent-style wide classes at the positions that vary"}
    lines = [f"Three variants of the Markush formula were built from {n} example compounds."]
    for name in VARIANT_NAMES:
        m = metrics[name]
        cov = f"{m.coverage * 100:.0f}%"
        ratio = "" if name == "narrow" else f", about {_fmt(m.est_compounds / base)} times the narrow variant"
        lines.append(
            f"- {name.capitalize()} ({desc[name]}): covers {m.n_covered} of {n} examples ({cov}); about "
            f"{_fmt(m.est_compounds)} compounds in theory{ratio}; {m.n_supported} of {m.n_classes} classes "
            f"({m.support_share * 100:.0f}%) have at least one example; the examples make up about "
            f"{_fmt_share(m.example_density)} of the covered space."
        )
    bad = [f"{k} ({v.coverage * 100:.0f}%)" for k, v in metrics.items() if v.coverage < 1.0]
    if bad:
        lines.append("Warning: coverage of the examples is below 100% for " + ", ".join(bad) + "; the specification must be corrected before use.")
    d_n, d_b = metrics["narrow"].example_density, metrics["broad"].example_density
    lines.append(
        f"Trade-off: going from narrow to broad multiplies the theoretical coverage by about "
        f"{_fmt(metrics['broad'].est_compounds / base)} while the same {n} examples stand behind it, so the share of the "
        f"covered space that is exemplified falls from {_fmt_share(d_n)} to {_fmt_share(d_b)}. The narrow variant is fully "
        f"supported but easy to design around; the broad variant protects the most but is the hardest to support with data."
    )
    weak = {k: v.weak_classes for k, v in metrics.items() if v.weak_classes}
    if weak:
        lines.append("Weakly supported classes (no example): " + "; ".join(f"{k}: {', '.join(v)}" for k, v in weak.items()) + ".")
    else:
        lines.append("Every class of every variant has at least one supporting example; the width comes from generalizing observed types and sizes.")
    if nesting.ok:
        lines.append("Nesting check passed: narrow is nested in medium and medium in broad, class by class.")
    else:
        lines.append("Nesting check FAILED: " + "; ".join(nesting.violations[:5]) + ".")
    lines.append("The compound counts are order-of-magnitude upper bounds: exactly enumerable classes are counted exactly, all others use heuristic weights from the rules file.")
    return "\n".join(lines)


# =============================================================================== entry point
@dataclass
class VariantSet:
    specs: dict[str, mk.MarkushSpec]
    metrics: dict[str, VariantMetrics]
    nesting: NestingReport
    comparison: pd.DataFrame
    support: pd.DataFrame
    summary: str
    proposals: list[ProposalOutcome] = field(default_factory=list)
    issues: list[ValidationIssue] = field(default_factory=list)


def build_variants(
    table: RGroupTable,
    rules: VariantRules | None = None,
    *,
    use_llm: bool = False,
    client: llm_mod.LLMClient | None = None,
) -> VariantSet:
    """Build NARROW, MEDIUM and BROAD specifications from one R-group table and evaluate them.

    ``use_llm=True`` asks ``llm.complete_json`` for generalization proposals for MEDIUM (``client`` or
    the environment configuration); proposals are verified with ``covers()`` before use. An LLM failure
    only adds a warning LLM_FAILED. Problems are reported in ``VariantSet.issues`` (severity levels),
    nothing is raised for data problems."""
    rules = rules or load_rules()
    issues: list[ValidationIssue] = list(table.issues)
    narrow = build_narrow(table)
    medium, i_med = build_medium(table, rules)
    broad, i_broad = build_broad(table, rules)
    issues += [i for i in i_med + i_broad if i not in issues]
    outcomes: list[ProposalOutcome] = []
    if use_llm:
        try:
            proposals = propose_generalizations(table, medium, client)
        except (llm_mod.LLMError, OSError) as exc:
            issues.append(_issue("warning", "LLM_FAILED", f"generalization proposals unavailable: {str(exc)[:300]}"))
        else:
            medium, outcomes = apply_proposals(table, medium, broad, proposals)
    specs = {"narrow": narrow, "medium": medium, "broad": broad}
    metrics = {k: evaluate_variant(k, s, table, rules) for k, s in specs.items()}
    for m in metrics.values():
        issues += m.issues
    nesting = check_nesting(narrow, medium, broad)
    issues += [_issue("error", "NESTING_VIOLATION", v) for v in nesting.violations]
    issues += check_estimate_order({k: m.est_compounds for k, m in metrics.items()})
    return VariantSet(
        specs=specs, metrics=metrics, nesting=nesting, comparison=comparison_table(metrics, nesting),
        support=support_table(metrics), summary=summarize_tradeoff(metrics, nesting), proposals=outcomes, issues=issues,
    )
