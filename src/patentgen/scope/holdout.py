"""K3: hold-out check — does a formula built on part of the examples still cover the rest?

For each fold the NARROW / MEDIUM / BROAD variants are rebuilt from the training compounds only and the
share of held-out compounds covered by :func:`patentgen.markush.core.covers` is measured. 5-fold by default,
leave-one-out when there are at most 40 compounds. The interpretation is generated from the numbers by
template, never by an LLM, and it is an internal heuristic about generalization, not a legal assessment.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import pandas as pd
from rdkit import Chem

from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import ValidationIssue

VARIANTS = ("narrow", "medium", "broad")
DISCLAIMER = ("This is an internal heuristic about whether the formula generalizes beyond the examples, "
              "not a legal assessment of validity or sufficiency of disclosure.")


@dataclass
class HoldoutResult:
    table: pd.DataFrame                   # index: variant; columns: mean_coverage, min_coverage, n_folds, n_held_out
    per_fold: pd.DataFrame = field(default_factory=pd.DataFrame)
    text: str = ""
    issues: list[ValidationIssue] = field(default_factory=list)


def folds(ids: list[str], n_splits: int = 5) -> list[list[str]]:
    """Deterministic folds in input order; leave-one-out when ``len(ids) <= 40``."""
    if len(ids) <= 40:
        return [[i] for i in ids]
    n_splits = max(2, min(n_splits, len(ids)))
    return [ids[k::n_splits] for k in range(n_splits)]


def _subtable(table: vr.RGroupTable, keep: list[str]) -> vr.RGroupTable:
    return vr.RGroupTable(core_smarts=table.core_smarts, frame=table.frame.loc[keep].copy(),
                          closures=list(table.closures), issues=[])


def run_holdout(table: vr.RGroupTable, *, n_splits: int = 5, rules: vr.VariantRules | None = None) -> HoldoutResult:
    """Cross-validated coverage of held-out compounds per variant."""
    rules = rules or vr.load_rules()
    ids = list(table.frame.index)
    issues: list[ValidationIssue] = []
    if len(ids) < 4:
        return HoldoutResult(table=pd.DataFrame(), text="Too few examples for a hold-out check (at least 4 needed).",
                             issues=[ValidationIssue(severity="warning", code="HOLDOUT_TOO_FEW",
                                                     message=f"{len(ids)} compounds: hold-out check skipped")])
    mols = {i: Chem.MolFromSmiles(s) for i, s in table.frame["smiles"].items()}
    rows = []
    for fold_no, held in enumerate(folds(ids, n_splits)):
        train = [i for i in ids if i not in held]
        if len(train) < 2:
            continue
        sub = _subtable(table, train)
        try:
            narrow = vr.build_narrow(sub)
            medium, m_iss = vr.build_medium(sub, rules)
            broad, b_iss = vr.build_broad(sub, rules)
        except ValueError as e:
            issues.append(ValidationIssue(severity="warning", code="HOLDOUT_FOLD_FAILED", refs=held,
                                          message=f"fold {fold_no}: {e}"))
            continue
        issues += [i for i in list(m_iss) + list(b_iss) if i.severity == "error"]
        specs = {"narrow": narrow, "medium": medium, "broad": broad}
        for name, spec in specs.items():
            covered = sum(1 for i in held if mols.get(i) is not None and mk.covers(spec, mols[i], i)[0])
            n = sum(1 for i in held if mols.get(i) is not None)
            rows.append({"fold": fold_no, "variant": name, "n_held_out": n,
                         "coverage": covered / n if n else float("nan")})
    per_fold = pd.DataFrame(rows)
    if per_fold.empty:
        return HoldoutResult(table=pd.DataFrame(), per_fold=per_fold, text="The hold-out check produced no folds.",
                             issues=issues)
    agg = (per_fold.groupby("variant")["coverage"].agg(mean_coverage="mean", min_coverage="min", n_folds="count")
           .reindex(list(VARIANTS)).dropna(how="all"))
    agg["n_held_out"] = per_fold.groupby("variant")["n_held_out"].sum().reindex(agg.index)
    res = HoldoutResult(table=agg, per_fold=per_fold, issues=issues)
    res.text = describe(res)
    if len(agg) == 3 and not (agg.loc["narrow", "mean_coverage"] <= agg.loc["medium", "mean_coverage"]
                              <= agg.loc["broad", "mean_coverage"]):
        res.issues.append(ValidationIssue(
            severity="warning", code="HOLDOUT_NOT_ORDERED",
            message="hold-out coverage is not narrow <= medium <= broad; check the generalization rules"))
    return res


def describe(res: HoldoutResult) -> str:
    """One paragraph from the numbers (template, no LLM)."""
    if res.table.empty:
        return "The hold-out check could not be run."
    n_folds = int(res.table["n_folds"].max())
    kind = "leave-one-out" if res.per_fold["n_held_out"].max() == 1 else f"{n_folds}-fold"
    parts = []
    for name in VARIANTS:
        if name in res.table.index:
            r = res.table.loc[name]
            parts.append(f"{name} covers {r['mean_coverage']:.0%} of the held-out compounds on average "
                         f"(worst fold {r['min_coverage']:.0%})")
    best = res.table["mean_coverage"].idxmax()
    worst = res.table["mean_coverage"].idxmin()
    reading = (f"The {worst} variant is the one that most depends on having seen a compound, "
               f"while {best} generalizes best.")
    if res.table.loc[best, "mean_coverage"] >= 0.9:
        reading += (" At this level the broader formula does cover compounds it was not built from, "
                    "which supports claiming beyond the literal examples.")
    elif res.table.loc[best, "mean_coverage"] <= 0.5:
        reading += (" Even the broadest formula misses most compounds it was not built from, so the claim "
                    "rests largely on the examples themselves.")
    return (f"Hold-out check ({kind}, {n_folds} folds): " + "; ".join(parts) + ". " + reading + " " + DISCLAIMER)


def holdout_coverage(mols, ids=None, *, n_splits: int = 5) -> pd.DataFrame:
    """Convenience for K7: build the R-group table from molecules and return ``variant x mean_coverage``."""
    res = mk.build_markush(list(mols), list(ids) if ids is not None else None)
    out = run_holdout(vr.table_from_decomposition(res.decomposition), n_splits=n_splits)
    return out.table[["mean_coverage"]] if not out.table.empty else out.table
