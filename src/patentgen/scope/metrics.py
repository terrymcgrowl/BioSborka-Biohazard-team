"""K1 part 3: scope metrics of one Markush variant.

All numbers are **internal heuristics for deciding how wide to claim**, not a legal assessment of validity.
Per variant: log10 of the estimated space size (B2 estimate), the share of sampled molecules that pass
sanitization and the RDKit FilterCatalog (PAINS, Brenk), the similarity of the sampled molecules to the
examples (median max Tanimoto, Morgan r=2/2048) with the share below 0.35 as the 'far zone', and the share
of classes supported by at least one example (B2).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Sequence

from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator
from rdkit.Chem.FilterCatalog import FilterCatalog, FilterCatalogParams

from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import ValidationIssue
from patentgen.scope import sampler as sp

FAR_ZONE_THRESHOLD = 0.35


@dataclass
class ScopeMetrics:
    name: str
    log10_size: float
    est_size: int
    n_sampled: int
    plausible_share: float          # sanitizes and has no PAINS/Brenk alert beyond those of the examples
    median_similarity: float        # median over sampled molecules of max Tanimoto to an example
    far_zone_share: float           # share with max Tanimoto < FAR_ZONE_THRESHOLD
    support_share: float            # B2: classes with at least one example
    example_coverage: float         # B2: examples covered by the variant
    sampled_smiles: list[str] = field(default_factory=list)
    similarities: list[float] = field(default_factory=list)
    issues: list[ValidationIssue] = field(default_factory=list)

    def row(self) -> dict[str, float | str | int]:
        return {"variant": self.name, "log10_size": round(self.log10_size, 2), "est_size": self.est_size,
                "n_sampled": self.n_sampled, "plausible_share": round(self.plausible_share, 3),
                "median_similarity": round(self.median_similarity, 3),
                "far_zone_share": round(self.far_zone_share, 3), "support_share": round(self.support_share, 3),
                "example_coverage": round(self.example_coverage, 3)}


@lru_cache(maxsize=1)
def _catalog() -> FilterCatalog:
    params = FilterCatalogParams()
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.PAINS)
    params.AddCatalog(FilterCatalogParams.FilterCatalogs.BRENK)
    return FilterCatalog(params)


@lru_cache(maxsize=1)
def _fpgen():
    return rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)


def fingerprints(mols: Sequence[Chem.Mol]) -> list:
    gen = _fpgen()
    return [gen.GetFingerprint(m) for m in mols if m is not None]


def alerts(mol: Chem.Mol) -> set[str]:
    """PAINS/Brenk alert names of one molecule."""
    return {m.GetDescription() for m in _catalog().GetMatches(mol)}


def plausible_share(mols: Sequence[Chem.Mol], baseline: set[str] | None = None) -> float:
    """Share of molecules that sanitize and carry no PAINS/Brenk alert outside ``baseline``.

    ``baseline`` is meant to hold the alerts of the examples: the scaffold of a real series often triggers
    an alert itself (e.g. an aniline or a terminal alkyne), and counting it would make every variant 0.
    """
    if not mols:
        return 0.0
    base = baseline or set()
    ok = 0
    for m in mols:
        try:
            Chem.SanitizeMol(Chem.Mol(m))
        except Exception:  # noqa: BLE001
            continue
        if not (alerts(m) - base):
            ok += 1
    return ok / len(mols)


def max_similarities(sampled: Sequence[Chem.Mol], examples: Sequence[Chem.Mol]) -> list[float]:
    """For each sampled molecule the largest Tanimoto similarity to an example (empty if either side is empty)."""
    ex_fps = fingerprints(examples)
    if not ex_fps:
        return []
    out = []
    for fp in fingerprints(sampled):
        sims = DataStructs.BulkTanimotoSimilarity(fp, ex_fps)
        out.append(max(sims) if sims else 0.0)
    return out


def _median(values: Sequence[float]) -> float:
    if not values:
        return 0.0
    s = sorted(values)
    mid = len(s) // 2
    return s[mid] if len(s) % 2 else (s[mid - 1] + s[mid]) / 2


def evaluate_scope(name: str, spec: mk.MarkushSpec, table: vr.RGroupTable, *, n: int = 500, seed: int = 0,
                   rules: vr.VariantRules | None = None, examples: Sequence[Chem.Mol] | None = None,
                   observed: dict[str, list[str]] | None = None) -> ScopeMetrics:
    """Metrics of one spec. ``examples``/``observed`` default to the molecules and groups of ``table``."""
    rules = rules or vr.load_rules()
    if examples is None:
        examples = [m for m in (Chem.MolFromSmiles(s) for s in table.frame["smiles"]) if m is not None]
    if observed is None:
        observed = sp.observed_groups(table)
    est, _open = vr.estimate_spec_size(spec, rules)
    sampled = sp.sample_space(spec, n=n, seed=seed, observed=observed)
    baseline: set[str] = set()
    for m in examples:
        baseline |= alerts(m)
    sims = max_similarities(sampled.molecules, examples)
    vm = vr.evaluate_variant(name, spec, table, rules)
    far = sum(1 for s in sims if s < FAR_ZONE_THRESHOLD) / len(sims) if sims else 0.0
    return ScopeMetrics(
        name=name, log10_size=math.log10(est) if est > 0 else 0.0, est_size=est, n_sampled=len(sampled.molecules),
        plausible_share=plausible_share(sampled.molecules, baseline), median_similarity=_median(sims), far_zone_share=far,
        support_share=vm.support_share, example_coverage=vm.coverage, sampled_smiles=list(sampled.smiles),
        similarities=sims, issues=list(sampled.issues) + list(vm.issues))
