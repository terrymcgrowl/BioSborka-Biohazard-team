"""K1 part 4: the Scope Slider — intermediate specs between NARROW and BROAD.

``build_steps`` generalizes one variable at a time, from the variable whose generalization adds the least
space to the one that adds the most, so every step is a superset of the previous one. ``run_slider``
measures each step (:mod:`patentgen.scope.metrics`) and marks the *knee*: the step with the largest gain in
log10 space size per unit increase of the far-zone share. The knee is a drafting hint, not a legal opinion.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Sequence

import pandas as pd
from rdkit import Chem

from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import ValidationIssue
from patentgen.scope import metrics as met
from patentgen.scope import sampler as sp


@dataclass
class SliderResult:
    table: pd.DataFrame                      # one row per step (see ScopeMetrics.row) + 'generalized'
    specs: list[mk.MarkushSpec] = field(default_factory=list)
    metrics: list[met.ScopeMetrics] = field(default_factory=list)
    knee: int | None = None                  # index of the knee step, None if it cannot be determined
    issues: list[ValidationIssue] = field(default_factory=list)

    @property
    def knee_step(self) -> dict | None:
        return None if self.knee is None else self.table.iloc[self.knee].to_dict()

    def __len__(self) -> int:
        return len(self.specs)


def _order_variables(narrow: mk.MarkushSpec, broad: mk.MarkushSpec, rules: vr.VariantRules) -> list[str]:
    """Variables that differ between NARROW and BROAD, ordered by how much space generalizing them adds."""
    out: list[tuple[float, str]] = []
    for name, var in narrow.variables.items():
        wide = broad.variables.get(name)
        if wide is None or [c.model_dump() for c in wide.allowed] == [c.model_dump() for c in var.allowed]:
            continue
        before = sum(vr.estimate_class_size(c, rules)[0] for c in var.allowed) or 1
        after = sum(vr.estimate_class_size(c, rules)[0] for c in wide.allowed) or 1
        out.append((after / before, name))
    return [name for _, name in sorted(out)]


def build_steps(narrow: mk.MarkushSpec, broad: mk.MarkushSpec, rules: vr.VariantRules | None = None,
                max_steps: int = 8) -> tuple[list[mk.MarkushSpec], list[str]]:
    """Specs from NARROW to BROAD, generalizing one variable per step; returns ``(specs, labels)``.

    With more variables than ``max_steps`` the remaining ones are generalized together in the last step, so
    the final spec always equals BROAD.
    """
    rules = rules or vr.load_rules()
    order = _order_variables(narrow, broad, rules)
    specs = [narrow.model_copy(deep=True)]
    labels = ["narrow"]
    if not order:
        return [narrow.model_copy(deep=True), broad.model_copy(deep=True)], ["narrow", "broad"]
    groups: list[list[str]] = [[n] for n in order]
    while len(groups) > max_steps - 1:  # keep room for the narrow step itself
        tail = groups.pop()
        groups[-1] = groups[-1] + tail
    for grp in groups:
        spec = specs[-1].model_copy(deep=True)
        for name in grp:
            spec.variables[name] = broad.variables[name].model_copy(deep=True)
        specs.append(spec)
        labels.append("+".join(grp))
    labels[-1] = labels[-1] + " (broad)"
    return specs, labels


def run_slider(variants: vr.VariantSet, table: vr.RGroupTable, *, n: int = 300, seed: int = 0,
               rules: vr.VariantRules | None = None, max_steps: int = 8) -> SliderResult:
    """Build the steps and measure each one. Deterministic for a fixed ``seed``."""
    rules = rules or vr.load_rules()
    specs, labels = build_steps(variants.specs["narrow"], variants.specs["broad"], rules, max_steps=max_steps)
    examples = [m for m in (Chem.MolFromSmiles(s) for s in table.frame["smiles"]) if m is not None]
    observed = sp.observed_groups(table)
    rows, metrics, issues = [], [], []
    for i, (spec, label) in enumerate(zip(specs, labels)):
        m = met.evaluate_scope(f"step{i}", spec, table, n=n, seed=seed, rules=rules, examples=examples,
                               observed=observed)
        metrics.append(m)
        issues += m.issues
        rows.append({"step": i, "generalized": label, **{k: v for k, v in m.row().items() if k != "variant"}})
    df = pd.DataFrame(rows).set_index("step")
    res = SliderResult(table=df, specs=specs, metrics=metrics, issues=issues)
    res.knee = _knee(df)
    if not df["log10_size"].is_monotonic_increasing:
        res.issues.append(ValidationIssue(severity="warning", code="SLIDER_NOT_MONOTONE",
                                          message="estimated space size does not grow monotonically across steps"))
    if (df["example_coverage"] < 1.0).any():
        res.issues.append(ValidationIssue(severity="error", code="SLIDER_COVERAGE_LOSS",
                                          message="a slider step does not cover all examples"))
    return res


def _knee(df: pd.DataFrame) -> int | None:
    """Step with the largest gain of log10 space size per unit increase of the far-zone share."""
    best, best_gain = None, None
    for i in range(1, len(df)):
        d_size = df["log10_size"].iloc[i] - df["log10_size"].iloc[i - 1]
        if d_size <= 0:
            continue
        d_far = max(df["far_zone_share"].iloc[i] - df["far_zone_share"].iloc[i - 1], 0.0)
        gain = d_size / (d_far + 0.01)  # +0.01: a step that adds no far zone is the best possible trade
        if best_gain is None or gain > best_gain:
            best, best_gain = i, gain
    return best


def describe(res: SliderResult) -> str:
    """Plain-English reading of the slider, from the numbers only (no LLM)."""
    if not len(res):
        return "The scope slider could not be built."
    first, last = res.table.iloc[0], res.table.iloc[-1]
    lines = [
        f"The slider has {len(res)} steps, from the narrow to the broad formula. "
        f"The estimated space grows from 10^{first['log10_size']:.1f} to 10^{last['log10_size']:.1f} compounds, "
        f"while the far zone (sampled molecules with a Tanimoto similarity below {met.FAR_ZONE_THRESHOLD} to every "
        f"example) goes from {first['far_zone_share']:.0%} to {last['far_zone_share']:.0%}.",
    ]
    if res.knee is not None:
        k = res.table.iloc[res.knee]
        lines.append(f"The best trade-off ('knee') is step {res.knee} ({k['generalized']}): "
                     f"10^{k['log10_size']:.1f} compounds at a far zone of {k['far_zone_share']:.0%} and "
                     f"{k['plausible_share']:.0%} of the sampled molecules free of extra structural alerts.")
    lines.append("These are internal heuristics for deciding how wide to claim, not a legal assessment.")
    return " ".join(lines)
