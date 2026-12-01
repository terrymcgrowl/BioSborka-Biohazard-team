"""Activity cliffs and Free-Wilson contributions over the example compounds (one assay, numeric values).

Activity cliff: two examples with Tanimoto similarity >= ``min_sim`` (Morgan r=2, 2048 bits) whose activities
differ at least ``min_fold`` times. With an R-group table the positions where the two differ are named, so a
cliff says "changing R2 from X to Y costs 25x": the substituent class of that position should not be
generalised over the weak group. Idea from matched-pair / activity-cliff analysis (rdkit/mmpdb, MoleculeACE);
the code here is our own and uses RDKit only.

Free-Wilson (Free & Wilson, J. Med. Chem. 1964): pIC50 = baseline + sum of group contributions, fitted by
ridge-regularised least squares on one-hot R-groups (groups seen once are folded into the baseline). On
10-30 compounds the numbers are a ranking hint for preferred substituents, not a predictive model.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Mapping, Sequence

import numpy as np
import pandas as pd
from rdkit import Chem, DataStructs
from rdkit.Chem import rdFingerprintGenerator

from patentgen.bio.units import to_nM
from patentgen.models import AssayResult

__all__ = ["Cliff", "FreeWilson", "values_nM", "find_cliffs", "free_wilson"]


@dataclass
class Cliff:
    strong: str  # compound id of the more active example
    weak: str
    similarity: float
    fold: float
    changes: dict[str, tuple[str, str]] = field(default_factory=dict)  # position -> (group strong, group weak)


@dataclass
class FreeWilson:
    table: pd.DataFrame  # position, group, n, contribution (pIC50 units, + = more active)
    baseline: float
    r2: float
    n_compounds: int


def values_nM(results: Sequence[AssayResult], assay_id: str) -> dict[str, float]:
    """Geometric mean of exact ('=') numeric results per compound for one assay, in nM."""
    by: dict[str, list[float]] = {}
    for r in results:
        v = to_nM(r.value, r.unit) if r.assay_id == assay_id and r.relation == "=" else None
        if r.compound_id and v and v > 0:
            by.setdefault(r.compound_id, []).append(v)
    return {k: math.exp(sum(map(math.log, v)) / len(v)) for k, v in by.items()}

def _fp(smiles: str):
    mol = Chem.MolFromSmiles(smiles)
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=2, fpSize=2048)
    return None if mol is None else gen.GetFingerprint(mol)


def find_cliffs(smiles: Mapping[str, str], values: Mapping[str, float], *, min_sim: float = 0.8,
                min_fold: float = 10.0, table=None, lower_is_better: bool = True) -> list[Cliff]:
    """Pairs that are similar but differ a lot in activity, strongest fold first."""
    ids = [i for i in smiles if i in values and values[i] > 0]
    fps = {i: _fp(smiles[i]) for i in ids}
    ids = [i for i in ids if fps[i] is not None]
    out: list[Cliff] = []
    for a in range(len(ids)):
        for b in range(a + 1, len(ids)):
            x, y = ids[a], ids[b]
            sim = DataStructs.TanimotoSimilarity(fps[x], fps[y])
            if sim < min_sim:
                continue
            fold = values[x] / values[y] if values[x] > values[y] else values[y] / values[x]
            if fold < min_fold:
                continue
            better = min if lower_is_better else max
            strong = x if values[x] == better(values[x], values[y]) else y
            weak = y if strong == x else x
            out.append(Cliff(strong, weak, round(sim, 3), round(fold, 1), _changes(table, strong, weak)))
    out.sort(key=lambda c: -c.fold)
    return out


def _changes(table, a: str, b: str) -> dict[str, tuple[str, str]]:
    if table is None or a not in table.frame.index or b not in table.frame.index:
        return {}
    out = {}
    for pos in table.positions:
        ga, gb = str(table.frame.at[a, pos]), str(table.frame.at[b, pos])
        if ga != gb:
            out[pos] = (ga, gb)
    return out


def free_wilson(table, values: Mapping[str, float], *, alpha: float = 1.0,
                lower_is_better: bool = True) -> FreeWilson | None:
    """Ridge fit of group contributions on an R-group table. None if there is nothing to fit."""
    ids = [i for i in table.frame.index if i in values and values[i] > 0]
    if len(ids) < 4:
        return None
    y = np.array([-math.log10(values[i] * 1e-9) for i in ids])  # pIC50
    if not lower_is_better:
        y = -y
    cols: list[tuple[str, str]] = []
    for pos in table.positions:
        groups = [str(table.frame.at[i, pos]) for i in ids]
        counts = {g: groups.count(g) for g in set(groups)}
        keep = sorted(g for g, n in counts.items() if n >= 2 and n < len(ids))
        cols += [(pos, g) for g in keep[:-1]] if len(keep) > 1 else []
    if not cols:
        return None
    X = np.array([[1.0 if str(table.frame.at[i, p]) == g else 0.0 for p, g in cols] for i in ids])
    Xa = np.hstack([np.ones((len(ids), 1)), X])
    beta = np.linalg.solve(Xa.T @ Xa + alpha * np.diag([0.0] + [1.0] * len(cols)), Xa.T @ y)
    pred = Xa @ beta
    ss = float(((y - y.mean()) ** 2).sum())
    r2 = 0.0 if ss == 0 else 1.0 - float(((y - pred) ** 2).sum()) / ss
    rows = [{"position": p, "group": g, "n": int(X[:, j].sum()), "contribution": round(float(beta[j + 1]), 2)}
            for j, (p, g) in enumerate(cols)]
    df = pd.DataFrame(rows).sort_values(["position", "contribution"], ascending=[True, False])
    return FreeWilson(df.reset_index(drop=True), round(float(beta[0]), 2), round(r2, 3), len(ids))
