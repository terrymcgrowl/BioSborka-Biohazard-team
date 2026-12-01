"""K4: SAR ladder of claim scope, derived from activity data.

For every Markush variable and substituent class this module counts how many examples carry a group of the
class, how many of them are in the best activity category, and which compound is the best one. From those
numbers it builds a ladder of nested scopes (tiers):

    broad          the classes of the base specification that have at least one example
    preferred      classes with n >= 3 examples and active rate >= 0.5        (thresholds configurable)
    more preferred classes with n >= 2 examples and active rate >= 0.7
    most preferred the single groups present in the top-activity compounds
    species        the top-activity compounds themselves

Every tier only narrows its parent: a class enters a tier only if a class of the parent tier contains it
(``markush.variants.class_subsumes``); a variable without a qualifying class keeps the parent's classes.
Texts (dependent claims, "In some embodiments, ..." sentences) come from templates and computed numbers
only; no LLM is used here. Compound numbers are never written: compounds appear as ``{{cmpd:ID}}``.

It also finds "inactive in scope": examples in the worst activity category that the base specification
covers, with the variable and group most likely responsible (ranked by how often that group goes with the
worst category among the examples). This is a statistical hint from the examples, not a SAR model.

Activity input is a plain mapping ``{compound_id: category}`` for one assay plus the category order
(best first); :func:`category_order` and :func:`categories_from_binning` derive both from A4
(``bio.binning``) without importing it.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Iterable, Mapping, Sequence

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field
from rdkit import Chem

from patentgen.bio.units import to_nM
from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import ActivityBin, Claim, ValidationIssue
from patentgen.render.sections import Narrowing, class_phrase, join_list

__all__ = [
    "SarConfig", "ClassStat", "Tier", "ClaimLadder", "InactiveCandidate", "InactiveFinding", "SarResult",
    "TIER_NAMES", "category_order", "categories_from_binning", "class_stats", "sar_table", "build_ladder",
    "find_inactive_in_scope", "render_dependent_claims", "render_claims_text", "render_embodiments", "build_sar",
]

#: tier names, widest first
TIER_NAMES: tuple[str, ...] = ("broad", "preferred", "more preferred", "most preferred", "species")
_EMBODIMENT_LEAD = {
    "broad": "In some embodiments",
    "preferred": "In some preferred embodiments",
    "more preferred": "In some more preferred embodiments",
    "most preferred": "In some most preferred embodiments",
}
_LOWER_IS_BETTER = ("ic50", "ec50", "ki", "kd", "gi50", "cc50", "ic90", "mic")


def _issue(severity: str, code: str, message: str, refs: Sequence[str] = ()) -> ValidationIssue:
    return ValidationIssue(severity=severity, code=code, message=message, refs=list(refs))  # type: ignore[arg-type]


# =============================================================================== configuration
class SarConfig(BaseModel):
    """Thresholds of the tiers. ``n_active_categories``: how many of the best categories count as active
    (1 = only the best category, as in the task statement)."""

    model_config = ConfigDict(extra="forbid")

    preferred_min_n: int = Field(3, ge=1)
    preferred_min_rate: float = Field(0.5, ge=0.0, le=1.0)
    more_preferred_min_n: int = Field(2, ge=1)
    more_preferred_min_rate: float = Field(0.7, ge=0.0, le=1.0)
    n_active_categories: int = Field(1, ge=1)
    max_species: int = Field(10, ge=1)


# =============================================================================== activity input
def category_order(bins: Iterable[ActivityBin], assay_id: str | None = None, *, measure: str = "IC50") -> list[str]:
    """Category labels best first. Bins are sorted by their lower bound in nM; for measures where a lower
    value is better (IC50, Ki, ...) the lowest bin is the best, otherwise the order is reversed.
    Raises ValueError if no bin is left or a unit is unknown."""
    chosen = [b for b in bins if assay_id is None or b.assay_id == assay_id]
    if not chosen:
        raise ValueError(f"no activity bins for assay {assay_id!r}")

    def low(b: ActivityBin) -> float:
        if b.min is None:
            return float("-inf")
        v = to_nM(b.min, b.unit)
        if v is None:
            raise ValueError(f"unknown unit {b.unit!r} in bin {b.label}")
        return v

    labels = [b.label for b in sorted(chosen, key=low)]
    lower_better = any(measure.lower().startswith(m) for m in _LOWER_IS_BETTER)
    return labels if lower_better else labels[::-1]


def categories_from_binning(binning: Any, assay_id: str) -> dict[str, str]:
    """``{compound_id: category}`` of one assay from a ``bio.binning.BinningResult`` (duck typing: ``.cells``
    maps ``(compound, assay)`` to an object with ``.category``). Cells without a category, or 'unclassified',
    are left out."""
    out: dict[str, str] = {}
    for (cid, aid), cell in getattr(binning, "cells", {}).items():
        cat = getattr(cell, "category", None)
        if aid == assay_id and cat and cat != "unclassified":
            out[str(cid)] = str(cat)
    return out


# =============================================================================== statistics
@dataclass
class ClassStat:
    """Support and activity of one class of one variable. ``level`` is the variant the class comes from
    ('broad' / 'medium' / 'narrow' or the base name)."""

    variable: str
    level: str
    cls: mk.SubstituentClass
    compound_ids: list[str]
    n_examples: int
    n_with_data: int
    n_active: int
    active_rate: float | None
    best_compound: str | None
    best_category: str | None

    @property
    def label(self) -> str:
        return self.cls.label


def _rank(order: Sequence[str]) -> dict[str, int]:
    return {c: i for i, c in enumerate(order)}


def _best(ids: Sequence[str], activity: Mapping[str, str], rank: Mapping[str, int],
          values: Mapping[str, float] | None) -> tuple[str | None, str | None]:
    rated = [i for i in ids if activity.get(i) in rank]
    if not rated:
        return None, None
    best = min(rated, key=lambda i: (rank[activity[i]], (values or {}).get(i, float("inf")), ids.index(i)))
    return best, activity[best]


def _members(cls: mk.SubstituentClass, obs: Sequence[vr.Obs]) -> list[str]:
    return [o.compound_id for o in obs if mk._class_accepts(cls, o.cls, o.mol)]


def _obs_by_var(table: vr.RGroupTable, spec: mk.MarkushSpec) -> dict[str, list[vr.Obs]]:
    out: dict[str, list[vr.Obs]] = {}
    for name, var in spec.variables.items():
        if name in table.frame.columns and var.kind not in ("atom", "index"):
            out[name] = [o for o in vr.observations(table.frame, name, []) if o.cls.type != "closure"]
    return out


def class_stats(
    table: vr.RGroupTable,
    specs: Mapping[str, mk.MarkushSpec],
    activity: Mapping[str, str],
    order: Sequence[str],
    config: SarConfig | None = None,
    values_nM: Mapping[str, float] | None = None,
) -> list[ClassStat]:
    """One :class:`ClassStat` per (spec, variable, class). ``specs`` maps a level name to a specification
    built on the same R-group table (usually ``VariantSet.specs``). ``values_nM`` (optional) breaks ties
    between compounds of the same category. Classes with the same label at the same variable are kept once
    (the first level wins)."""
    cfg = config or SarConfig()
    rank = _rank(order)
    active = set(order[: cfg.n_active_categories])
    out: list[ClassStat] = []
    seen: set[tuple[str, str]] = set()
    for level, spec in specs.items():
        for var, obs in _obs_by_var(table, spec).items():
            for cls in spec.variables[var].allowed:
                if (var, cls.label) in seen:
                    continue
                seen.add((var, cls.label))
                ids = _members(cls, obs)
                rated = [i for i in ids if activity.get(i) in rank]
                n_act = sum(1 for i in rated if activity[i] in active)
                best, best_cat = _best(ids, activity, rank, values_nM)
                out.append(ClassStat(var, level, cls, ids, len(ids), len(rated), n_act,
                                     (n_act / len(rated)) if rated else None, best, best_cat))
    return out


def sar_table(stats: Sequence[ClassStat]) -> pd.DataFrame:
    """SAR table: one row per variable and class, sorted by variable and level."""
    rows = [{
        "variable": s.variable, "level": s.level, "class": s.label, "n_examples": s.n_examples,
        "n_with_data": s.n_with_data, "n_active": s.n_active,
        "active_rate": None if s.active_rate is None else round(s.active_rate, 3),
        "best_compound": s.best_compound, "best_category": s.best_category,
        "compounds": ", ".join(s.compound_ids),
    } for s in stats]
    df = pd.DataFrame(rows, columns=["variable", "level", "class", "n_examples", "n_with_data", "n_active",
                                     "active_rate", "best_compound", "best_category", "compounds"])
    if len(df):
        df["_v"] = df["variable"].str.extract(r"(\d+)$", expand=False).fillna("0").astype(int)
        df = df.sort_values(["_v", "variable"], kind="stable").drop(columns="_v").reset_index(drop=True)
    return df


# =============================================================================== ladder
@dataclass
class Tier:
    """One rung. ``restrictions`` holds only the variables this tier narrows relative to its parent;
    ``effective`` holds the classes of every variable at this tier. ``species`` is set only for 'species'."""

    name: str
    restrictions: dict[str, list[mk.SubstituentClass]] = field(default_factory=dict)
    effective: dict[str, list[mk.SubstituentClass]] = field(default_factory=dict)
    species: list[str] = field(default_factory=list)
    evidence: dict[str, list[str]] = field(default_factory=dict)  # variable -> 'C1-4 alkyl: 4/5 active (80%)'


@dataclass
class ClaimLadder:
    """Nested tiers, widest first. Tiers that would not narrow their parent are left out (info issue)."""

    base: mk.MarkushSpec
    tiers: list[Tier]
    issues: list[ValidationIssue] = field(default_factory=list)

    def tier(self, name: str) -> Tier | None:
        return next((t for t in self.tiers if t.name == name), None)

    def class_tiers(self) -> list[Tier]:
        return [t for t in self.tiers if t.name != "species"]

    def to_narrowings(self) -> list[Narrowing]:
        """Chain of ``render.sections.Narrowing`` for ``SectionContext.narrowings``: the first narrows claim 1,
        each next one narrows the previous one. Species are left out (B3 claims the compounds itself)."""
        out: list[Narrowing] = []
        for t in self.class_tiers():
            if t.restrictions:
                out.append(Narrowing(restrictions={k: list(v) for k, v in t.restrictions.items()},
                                     depends_on=1 if not out else len(out) + 1))
        return out

    def is_nested(self) -> list[str]:
        """Problems with the nesting (empty = every tier lies inside its parent, variable by variable)."""
        problems: list[str] = []
        parent = {k: list(v.allowed) for k, v in self.base.variables.items()}
        for t in self.class_tiers():
            for var, classes in t.effective.items():
                for c in classes:
                    if not any(vr.class_subsumes(p, c) for p in parent.get(var, [])):
                        problems.append(f"{t.name}: {var} {c.label} is not inside its parent")
            parent = t.effective
        return problems


def _prune(classes: Sequence[mk.SubstituentClass]) -> list[mk.SubstituentClass]:
    """Drop classes contained in another class of the same list (keeps the first of two equal ones)."""
    keep: list[mk.SubstituentClass] = []
    for i, c in enumerate(classes):
        dominated = any(
            j != i and vr.class_subsumes(o, c) and (not vr.class_subsumes(c, o) or j < i)
            for j, o in enumerate(classes)
        )
        if not dominated:
            keep.append(c)
    return keep


def _is_literal(s: ClassStat) -> bool:
    return s.cls.type in ("literal", "other")


def _same(a: Sequence[mk.SubstituentClass], b: Sequence[mk.SubstituentClass]) -> bool:
    return sorted(c.label for c in a) == sorted(c.label for c in b)


def _ev(s: ClassStat) -> str:
    if s.active_rate is None:
        return f"{s.label}: {s.n_examples} example(s), no activity data"
    return f"{s.label}: {s.n_active}/{s.n_with_data} active ({s.active_rate:.0%})"


def _inside(table: vr.RGroupTable, spec: mk.MarkushSpec, effective: Mapping[str, Sequence[mk.SubstituentClass]]) -> set[str]:
    """Compound ids whose group at every variable is accepted by a class of ``effective``."""
    ok = {str(i) for i in table.frame.index}
    for var, obs in _obs_by_var(table, spec).items():
        classes = effective.get(var)
        if classes is None:
            continue
        good = {o.compound_id for o in obs if any(mk._class_accepts(c, o.cls, o.mol) for c in classes)}
        ok &= good
    return ok


def _narrow_tier(name: str, parent: Mapping[str, list[mk.SubstituentClass]], stats: Sequence[ClassStat],
                 accept) -> Tier:
    tier = Tier(name)
    eff: dict[str, list[mk.SubstituentClass]] = {}
    for var, pclasses in parent.items():
        cand = [s for s in stats if s.variable == var and accept(s)
                and any(vr.class_subsumes(p, s.cls) for p in pclasses)]
        chosen = _prune([s.cls for s in cand])
        if chosen and not _same(chosen, pclasses):
            eff[var] = chosen
            tier.restrictions[var] = chosen
            labels = {c.label for c in chosen}
            tier.evidence[var] = [_ev(s) for s in cand if s.label in labels]
        else:
            eff[var] = list(pclasses)
    tier.effective = eff
    return tier


def build_ladder(
    table: vr.RGroupTable,
    specs: Mapping[str, mk.MarkushSpec] | vr.VariantSet,
    activity: Mapping[str, str],
    order: Sequence[str],
    config: SarConfig | None = None,
    *,
    base: str = "broad",
    values_nM: Mapping[str, float] | None = None,
) -> tuple[ClaimLadder, list[ClassStat]]:
    """Ladder of nested tiers + the class statistics it was built from. ``specs`` is ``VariantSet`` or a
    mapping level -> spec on the same R-group table; ``base`` names the claim-1 specification (default
    'broad'). Candidate classes for the inner tiers come from every given spec (broad, medium, narrow).
    Never raises on data: problems are issues. Raises ValueError if ``base`` is not in ``specs``."""
    cfg = config or SarConfig()
    spec_map = dict(specs.specs) if isinstance(specs, vr.VariantSet) else dict(specs)
    if base not in spec_map:
        raise ValueError(f"base spec {base!r} not in {sorted(spec_map)}")
    ordered = {base: spec_map[base], **{k: v for k, v in spec_map.items() if k != base}}
    stats = class_stats(table, ordered, activity, order, cfg, values_nM)
    issues: list[ValidationIssue] = []
    base_spec = spec_map[base]
    ids = [str(i) for i in table.frame.index]
    rated = [i for i in ids if activity.get(i) in set(order)]
    if not rated:
        issues.append(_issue("warning", "SAR_NO_ACTIVITY", "no example has an activity category; only the broad tier is built"))
    unknown = sorted({c for c in activity.values() if c not in set(order)})
    if unknown:
        issues.append(_issue("warning", "SAR_UNKNOWN_CATEGORY", f"categories not in the order are ignored: {', '.join(unknown)}"))

    top_level = [s for s in stats if s.level == base]
    root = {k: list(v.allowed) for k, v in base_spec.variables.items() if k in _obs_by_var(table, base_spec)}
    tiers: list[Tier] = []

    t_broad = _narrow_tier("broad", root, top_level, lambda s: s.n_examples >= 1)
    tiers.append(t_broad)
    parent = t_broad.effective
    if rated:
        # preferred tiers are made of classes; single groups (literals) are the 'most preferred' tier
        rules = [
            ("preferred", lambda s: not _is_literal(s) and s.n_with_data >= cfg.preferred_min_n
             and (s.active_rate or 0) >= cfg.preferred_min_rate),
            ("more preferred", lambda s: not _is_literal(s) and s.n_with_data >= cfg.more_preferred_min_n
             and (s.active_rate or 0) >= cfg.more_preferred_min_rate),
        ]
        for name, accept in rules:
            t = _narrow_tier(name, parent, stats, accept)
            tiers.append(t)
            parent = t.effective
        active = set(order[: cfg.n_active_categories])
        top_ids = [i for i in ids if activity.get(i) in active]
        literal_ok = lambda s: s.cls.type in ("literal", "hydrogen") and any(i in top_ids for i in s.compound_ids)  # noqa: E731
        t = _narrow_tier("most preferred", parent, stats, literal_ok)
        tiers.append(t)
        rank = _rank(order)
        inside = _inside(table, base_spec, t.effective)
        outside = [i for i in top_ids if i not in inside]
        if outside:
            issues.append(_issue("info", "SAR_SPECIES_OUTSIDE_TIER", "top compounds outside the most preferred "
                                 f"tier are not in the species claim: {', '.join(outside)}", outside))
        top_ids = [i for i in top_ids if i in inside]
        species = sorted(top_ids, key=lambda i: (rank[activity[i]], (values_nM or {}).get(i, float("inf")), ids.index(i)))
        if len(species) > cfg.max_species:
            issues.append(_issue("info", "SAR_SPECIES_TRUNCATED", f"{len(species)} top compounds, the first {cfg.max_species} are kept"))
        tiers.append(Tier("species", effective=dict(t.effective), species=species[: cfg.max_species]))

    kept: list[Tier] = []
    for t in tiers:
        if t.name == "species" and not t.species:
            issues.append(_issue("info", "SAR_TIER_EMPTY", "no compound of the best category lies inside the "
                                 "most preferred tier: no species tier"))
        elif t.name not in ("species", "broad") and not t.restrictions:
            issues.append(_issue("info", "SAR_TIER_EMPTY", f"tier '{t.name}' does not narrow its parent with the "
                                 "current thresholds and is left out"))
        else:
            kept.append(t)
    weak = [f"{s.variable}: {s.label}" for s in top_level if s.n_examples == 0]
    if weak:
        issues.append(_issue("warning", "SAR_UNSUPPORTED_CLASS", "classes of the base formula without any example "
                             f"(left out of every tier): {', '.join(weak)}"))
    ladder = ClaimLadder(base=base_spec, tiers=kept, issues=issues)
    for p in ladder.is_nested():
        issues.append(_issue("error", "SAR_NOT_NESTED", p))
    return ladder, stats


# =============================================================================== inactive in scope
@dataclass
class InactiveCandidate:
    variable: str
    group: str  # fragment SMILES with the attachment point
    is_hydrogen: bool
    n_with_group: int
    n_worst_with_group: int
    worst_rate: float


@dataclass
class InactiveFinding:
    """An example in the worst category inside the base scope. ``candidates`` are ranked: first = most
    likely responsible variable/group; ``confidence`` is 'low' when the first two candidates tie."""

    compound_id: str
    category: str
    candidates: list[InactiveCandidate]
    confidence: str

    @property
    def variable(self) -> str | None:
        return self.candidates[0].variable if self.candidates else None

    @property
    def group(self) -> str | None:
        return self.candidates[0].group if self.candidates else None

    def sentence(self) -> str:
        """Plain-English summary from the numbers only."""
        head = f"Compound {{{{cmpd:{self.compound_id}}}}} (category {self.category}) is inside the claimed scope"
        if not self.candidates:
            return head + "."
        c = self.candidates[0]
        group = "hydrogen" if c.is_hydrogen else f"{{{{group:{_plain(c.group)}}}}}"
        return (f"{head}; the most likely cause is {c.variable} = {group}, found in "
                f"{c.n_with_group} example(s), {c.n_worst_with_group} of them in category {self.category} "
                f"(confidence: {self.confidence}).")


def _plain(fragment: str) -> str:
    """Fragment SMILES with a bare '*' attachment point, as ``{{group:...}}`` expects."""
    mol = Chem.MolFromSmiles(fragment, sanitize=False)
    if mol is None:
        return fragment
    for a in mol.GetAtoms():
        a.SetAtomMapNum(0)
    try:
        return Chem.MolToSmiles(mol)
    except Exception:  # pragma: no cover - defensive
        return fragment


def find_inactive_in_scope(
    table: vr.RGroupTable,
    spec: mk.MarkushSpec,
    activity: Mapping[str, str],
    order: Sequence[str],
) -> list[InactiveFinding]:
    """Examples in the worst category (``order[-1]``) covered by ``spec`` (``markush.core.covers``), each with
    the variables ranked by the share of worst-category examples among the examples that carry the same group
    (ties: the rarer group first). Needs at least two categories."""
    if len(order) < 2:
        return []
    worst = order[-1]
    rank = set(order)
    obs = _obs_by_var(table, spec)
    by_var: dict[str, dict[str, vr.Obs]] = {v: {o.compound_id: o for o in lst} for v, lst in obs.items()}
    out: list[InactiveFinding] = []
    for cid, smi in table.frame["smiles"].items():
        cid = str(cid)
        if activity.get(cid) != worst:
            continue
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None or not mk.covers(spec, mol, cid)[0]:
            continue
        cands: list[InactiveCandidate] = []
        for var, m in by_var.items():
            o = m.get(cid)
            if o is None:
                continue
            same = [k for k, x in m.items() if x.key == o.key and activity.get(k) in rank]
            n_worst = sum(1 for k in same if activity[k] == worst)
            cands.append(InactiveCandidate(var, o.fragment, o.cls.type == "hydrogen", len(same), n_worst, n_worst / len(same) if same else 0.0))
        cands.sort(key=lambda c: (-c.worst_rate, c.n_with_group, c.variable))
        tie = len(cands) > 1 and (cands[0].worst_rate, cands[0].n_with_group) == (cands[1].worst_rate, cands[1].n_with_group)
        out.append(InactiveFinding(cid, worst, cands, "low" if tie or not cands else "medium"))
    return out


# =============================================================================== rendering (templates only)
def _clause(name: str, classes: Sequence[mk.SubstituentClass], kind: str) -> str:
    phrases = [class_phrase(c, kind) for c in classes]
    if len(phrases) == 1:
        return f"{name} is {phrases[0]}"
    if len(phrases) == 2:
        return f"{name} is {join_list(phrases, 'or')}"
    return f"{name} is selected from {join_list(phrases)}"


def _clauses(ladder: ClaimLadder, restrictions: Mapping[str, Sequence[mk.SubstituentClass]]) -> str:
    parts = [_clause(n, cl, ladder.base.variables[n].kind) for n, cl in restrictions.items()]
    return parts[0] if len(parts) == 1 else "; ".join(parts[:-1]) + "; and " + parts[-1]


def render_dependent_claims(ladder: ClaimLadder, *, parent: int = 1, start: int = 2) -> list[Claim]:
    """Dependent claims of the ladder, each narrowing the previous one: ``The compound of claim N, wherein
    R2 is ...``; the species tier becomes ``... wherein the compound is selected from the group consisting of
    compound {{cmpd:a}}, ...``. Numbers ``start``, ``start + 1``, ...; the first depends on ``parent``."""
    out: list[Claim] = []
    prev = parent
    for t in ladder.tiers:
        if t.name == "species":
            if not t.species:
                continue
            items = join_list([f"compound {{{{cmpd:{i}}}}}" for i in t.species])
            what = (f"the compound is {items}" if len(t.species) == 1
                    else f"the compound is selected from the group consisting of {items}")
        elif t.restrictions:
            what = _clauses(ladder, t.restrictions)
        else:
            continue
        num = start + len(out)
        out.append(Claim(number=num, depends_on=[prev], text=f"The compound of claim {prev}, wherein {what}."))
        prev = num
    return out


def render_claims_text(claims: Sequence[Claim]) -> str:
    return "\n\n".join(f"{c.number}. {c.text}" for c in claims)


def render_embodiments(ladder: ClaimLadder) -> list[str]:
    """Summary / Detailed Description sentences: ``In some embodiments, R2 is ...``; one sentence per variable
    and tier (the widest tier repeats the base definition only where it was narrowed)."""
    out: list[str] = []
    for t in ladder.tiers:
        if t.name == "species":
            if t.species:
                items = join_list([f"compound {{{{cmpd:{i}}}}}" for i in t.species])
                what = items if len(t.species) == 1 else f"selected from the group consisting of {items}"
                out.append(f"In some embodiments, the compound is {what}, or a pharmaceutically acceptable salt thereof.")
            continue
        lead = _EMBODIMENT_LEAD[t.name]
        for var, classes in t.restrictions.items():
            out.append(f"{lead}, {_clause(var, classes, ladder.base.variables[var].kind)}.")
    return out


# =============================================================================== one call
@dataclass
class SarResult:
    table: pd.DataFrame
    stats: list[ClassStat]
    ladder: ClaimLadder
    inactive_in_scope: list[InactiveFinding]
    claims: list[Claim]
    embodiments: list[str]
    issues: list[ValidationIssue]


def build_sar(
    table: vr.RGroupTable,
    specs: Mapping[str, mk.MarkushSpec] | vr.VariantSet,
    activity: Mapping[str, str],
    order: Sequence[str],
    config: SarConfig | None = None,
    *,
    base: str = "broad",
    values_nM: Mapping[str, float] | None = None,
    parent_claim: int = 1,
    start_claim: int = 2,
) -> SarResult:
    """SAR table + ladder + inactive-in-scope + rendered dependent claims and embodiment sentences."""
    ladder, stats = build_ladder(table, specs, activity, order, config, base=base, values_nM=values_nM)
    inactive = find_inactive_in_scope(table, ladder.base, activity, order)
    issues = list(ladder.issues)
    for f in inactive:
        issues.append(_issue("warning", "INACTIVE_IN_SCOPE", f.sentence(), [f.compound_id] + ([f.variable] if f.variable else [])))
    claims = render_dependent_claims(ladder, parent=parent_claim, start=start_claim)
    return SarResult(sar_table(stats), stats, ladder, inactive, claims, render_embodiments(ladder), issues)
