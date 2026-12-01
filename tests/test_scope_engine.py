"""K1-K3: fragment library, sampler, scope metrics, slider, map and hold-out."""
from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.scope import fragments as frg
from patentgen.scope import holdout as ho
from patentgen.scope import metrics as met
from patentgen.scope import sampler as sp
from patentgen.scope import slider as sl
from test_markush_core import SERIES

SET02 = Path(__file__).resolve().parents[1] / "data/set02_chembl3638592/clean/inputs/structures.sdf"


@pytest.fixture(scope="module")
def series():
    mols = [Chem.MolFromSmiles(s) for s in SERIES.values()]
    res = mk.build_markush(mols, list(SERIES))
    table = vr.table_from_decomposition(res.decomposition)
    return table, vr.build_variants(table)


@pytest.fixture(scope="module")
def set02():
    mols = [m for m in Chem.SDMolSupplier(str(SET02)) if m is not None]
    res = mk.build_markush(mols, [f"c{i}" for i in range(len(mols))])
    table = vr.table_from_decomposition(res.decomposition)
    return table, vr.build_variants(table)


# ---------------------------------------------------------------- fragments (K1.1)
def test_every_library_fragment_parses_and_has_one_attachment() -> None:
    for typ, frags in frg.library().items():
        assert frags, typ
        for f in frags:
            mol = Chem.MolFromSmiles(f.replace("*", "[*:1]", 1))
            assert mol is not None, (typ, f)
            assert sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 0) == 1, (typ, f)


def test_fragments_respect_the_carbon_range() -> None:
    cls = mk.SubstituentClass(type="alkyl", min_c=1, max_c=3)
    got = frg.fragments_for(cls)
    assert got and all(mk.classify_group(f.replace("*", "[*:1]", 1)).max_c <= 3 for f in got)
    assert frg.fragments_for(mk.SubstituentClass(type="literal", smarts="*C(=O)N(C)C")) == ["*C(=O)N(C)C"]


# ---------------------------------------------------------------- sampler (K1.2)
def test_sampling_is_deterministic_and_unique(set02) -> None:
    table, vs = set02
    obs = sp.observed_groups(table)
    a = sp.sample_space(vs.specs["medium"], n=40, seed=0, observed=obs)
    b = sp.sample_space(vs.specs["medium"], n=40, seed=0, observed=obs)
    assert a.smiles == b.smiles and len(set(a.smiles)) == len(a.smiles)
    assert sp.sample_space(vs.specs["medium"], n=40, seed=1, observed=obs).smiles != a.smiles


def test_sampled_molecules_are_covered_by_their_spec(set02) -> None:
    table, vs = set02
    spec = vs.specs["medium"]
    res = sp.sample_space(spec, n=15, seed=0, observed=sp.observed_groups(table))
    assert len(res) >= 10
    covered = sum(1 for m in res.molecules if mk.covers(spec, m)[0])
    assert covered / len(res) >= 0.9  # a few fall out through tautomer canonicalization


# ---------------------------------------------------------------- metrics (K1.3)
def test_scope_metrics_grow_from_narrow_to_broad(set02) -> None:
    table, vs = set02
    rows = [met.evaluate_scope(k, vs.specs[k], table, n=60) for k in ("narrow", "medium", "broad")]
    assert rows[0].log10_size < rows[1].log10_size < rows[2].log10_size
    assert all(r.example_coverage == 1.0 for r in rows)
    assert all(0.0 <= r.plausible_share <= 1.0 and 0.0 <= r.far_zone_share <= 1.0 for r in rows)
    assert rows[0].median_similarity >= rows[2].median_similarity  # broader = further from the examples


def test_plausible_share_ignores_alerts_the_examples_already_have() -> None:
    mol = Chem.MolFromSmiles("Nc1ccc(C#C)cn1")  # aniline + terminal alkyne: Brenk alerts
    assert met.plausible_share([mol]) == 0.0
    assert met.plausible_share([mol], met.alerts(mol)) == 1.0


# ---------------------------------------------------------------- slider (K1.4)
def test_slider_steps_grow_and_keep_every_example(set02) -> None:
    table, vs = set02
    res = sl.run_slider(vs, table, n=50, seed=0)
    assert len(res) >= 3
    assert res.table["log10_size"].is_monotonic_increasing
    assert (res.table["example_coverage"] == 1.0).all()
    assert res.specs[-1].variables.keys() == vs.specs["broad"].variables.keys()
    assert res.knee is not None and "knee" in sl.describe(res)
    again = sl.run_slider(vs, table, n=50, seed=0)
    assert again.table.equals(res.table)  # deterministic


def test_slider_without_differences_falls_back_to_two_steps(series) -> None:
    table, vs = series
    specs, labels = sl.build_steps(vs.specs["narrow"], vs.specs["narrow"])
    assert len(specs) == 2 and labels == ["narrow", "broad"]


# ---------------------------------------------------------------- hold-out (K3)
def test_holdout_orders_narrow_below_broad(set02) -> None:
    table, _ = set02
    res = ho.run_holdout(table)
    assert list(res.table.index) == ["narrow", "medium", "broad"]
    assert res.table.loc["narrow", "mean_coverage"] < res.table.loc["medium", "mean_coverage"]
    assert res.table.loc["medium", "mean_coverage"] <= res.table.loc["broad", "mean_coverage"]
    assert "internal heuristic" in res.text and "leave-one-out" in res.text


def test_holdout_skips_tiny_series(series) -> None:
    table, _ = series
    small = vr.RGroupTable(core_smarts=table.core_smarts, frame=table.frame.iloc[:3], closures=[], issues=[])
    res = ho.run_holdout(small)
    assert res.table.empty and [i.code for i in res.issues] == ["HOLDOUT_TOO_FEW"]


# ---------------------------------------------------------------- map (K2)
def test_map_and_curve_are_written_and_small(set02, tmp_path: Path) -> None:
    pytest.importorskip("sklearn")
    table, vs = set02
    res = sl.run_slider(vs, table, n=40, seed=0)
    curve = __import__("patentgen.scope.map", fromlist=["x"]).plot_scope_curve(res, tmp_path / "curve.png")
    smap = __import__("patentgen.scope.map", fromlist=["x"])
    space = smap.plot_scope_map(list(table.frame["smiles"]), res.metrics[-1].sampled_smiles,
                                {i: "A" for i in list(table.frame.index)[:5]}, tmp_path / "map.png",
                                ids=list(table.frame.index))
    for p in (curve, space):
        assert p.exists() and p.stat().st_size < 1_000_000
