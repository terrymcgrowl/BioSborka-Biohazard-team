"""Tests for patentgen.scope.sar (task K4): SAR table, claim ladder, inactive-in-scope.

Fixture: the hand-built 15-compound indazole series of tests/test_markush_core.py with a hand-made
activity table (test data only, not a claim about real compounds). Categories A (best) .. C (worst).
"""
from __future__ import annotations

import re

import pytest
from rdkit import Chem

from patentgen.bio.binning import bin_results, parse_bins_spec
from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import AssayResult, Compound, Source
from patentgen.render import sections as sec
from patentgen.scope import sar

from test_markush_core import SERIES

# hand-made: small alkyl at R1 + H at R2 + halo at R3 -> A; R2 substituted -> B; H/benzyl/pyridyl -> C
ACTIVITY = {
    "s01": "C", "s02": "A", "s03": "A", "s04": "B", "s05": "B", "s06": "C", "s07": "A", "s08": "B",
    "s09": "C", "s10": "A", "s11": "B", "s12": "B", "s13": "A", "s14": "C", "s15": "B",
}
ORDER = ["A", "B", "C"]


@pytest.fixture(scope="module")
def table() -> vr.RGroupTable:
    res = mk.build_markush([Chem.MolFromSmiles(s) for s in SERIES.values()], list(SERIES))
    return vr.table_from_decomposition(res.decomposition)


@pytest.fixture(scope="module")
def vset(table: vr.RGroupTable) -> vr.VariantSet:
    return vr.build_variants(table)


@pytest.fixture(scope="module")
def result(table: vr.RGroupTable, vset: vr.VariantSet) -> sar.SarResult:
    return sar.build_sar(table, vset, ACTIVITY, ORDER)


def _row(df, var: str, cls: str):
    sel = df[(df["variable"] == var) & (df["class"] == cls)]
    assert len(sel) == 1, (var, cls, df[["variable", "class"]].values.tolist())
    return sel.iloc[0]


# ------------------------------------------------------------------------------------ activity input
def test_category_order_lower_is_better_and_reverse() -> None:
    bins = parse_bins_spec("A: <50; B: 50-1000; C: >=1000", "usp1")
    assert sar.category_order(bins, "usp1") == ["A", "B", "C"]
    assert sar.category_order(bins, "usp1", measure="% inhibition") == ["C", "B", "A"]


def test_category_order_mixed_units() -> None:
    bins = parse_bins_spec("C: >=1; B: 0.05-1; A: <0.05", "x", unit="uM")
    assert sar.category_order(bins) == ["A", "B", "C"]
    with pytest.raises(ValueError):
        sar.category_order(bins, "other")


def test_categories_from_binning_skips_missing_and_other_assays() -> None:
    src = Source(file="t.csv")
    results = [
        AssayResult(compound_id="s02", assay_id="usp1", value=10, unit="nM", source=src),
        AssayResult(compound_id="s04", assay_id="usp1", value=300, unit="nM", source=src),
        AssayResult(compound_id="s01", assay_id="usp1", value=None, raw="ND", source=src),
        AssayResult(compound_id="s02", assay_id="cell", value=5, unit="nM", source=src),
    ]
    bins = parse_bins_spec("A: <50; B: 50-1000; C: >=1000", "usp1") + parse_bins_spec("A: <50; B: >=50", "cell")
    cats = sar.categories_from_binning(bin_results(results, bins), "usp1")
    assert cats == {"s02": "A", "s04": "B"}


# ------------------------------------------------------------------------------------ SAR table
def test_sar_table_counts(result: sar.SarResult) -> None:
    df = result.table
    halo = _row(df, "R3", "halo")
    assert (halo.n_examples, halo.n_with_data, halo.n_active) == (10, 10, 5)
    assert halo.active_rate == 0.5 and halo.best_category == "A"
    h2 = _row(df, "R2", "hydrogen")
    assert (h2.n_examples, h2.n_active) == (9, 5)
    cl = _row(df, "R3", "group *Cl")
    assert cl.n_examples == 5 and cl.n_active == 3
    assert set(df["level"]) == {"broad", "medium", "narrow"}


def test_best_compound_uses_values_for_ties(table, vset) -> None:
    values = {"s13": 1.0, "s02": 40.0}
    stats = sar.class_stats(table, {"broad": vset.specs["broad"]}, ACTIVITY, ORDER, values_nM=values)
    halo = next(s for s in stats if s.variable == "R3" and s.label == "halo")
    assert halo.best_compound == "s13"


# ------------------------------------------------------------------------------------ ladder
def test_tiers_are_nested(result: sar.SarResult) -> None:
    assert result.ladder.is_nested() == []
    names = [t.name for t in result.ladder.tiers]
    assert names == [n for n in sar.TIER_NAMES if n in names]  # order kept
    assert "preferred" in names and "most preferred" in names and "species" in names


def test_preferred_tier_follows_thresholds(result: sar.SarResult) -> None:
    pref = result.ladder.tier("preferred")
    assert {k: [c.label for c in v] for k, v in pref.restrictions.items()} == {"R2": ["hydrogen"], "R3": ["halo"]}
    assert pref.evidence["R3"] == ["halo: 5/10 active (50%)"]


def test_thresholds_are_configurable(table, vset) -> None:
    strict = sar.SarConfig(preferred_min_rate=0.9, more_preferred_min_rate=0.95)
    ladder, _ = sar.build_ladder(table, vset, ACTIVITY, ORDER, strict)
    assert ladder.tier("preferred") is None
    assert any(i.code == "SAR_TIER_EMPTY" for i in ladder.issues)
    loose = sar.SarConfig(n_active_categories=2)  # A and B count as active
    ladder2, stats2 = sar.build_ladder(table, vset, ACTIVITY, ORDER, loose)
    h2 = next(s for s in stats2 if s.variable == "R2" and s.label == "hydrogen")
    assert h2.n_active == 7


def test_species_are_top_compounds_inside_last_tier(result: sar.SarResult, table) -> None:
    sp = result.ladder.tier("species")
    assert sp.species == ["s02", "s03", "s07", "s10", "s13"]
    last = result.ladder.tier("most preferred").effective
    inside = sar._inside(table, result.ladder.base, last)
    assert set(sp.species) <= inside


def test_top_compound_outside_tier_is_reported(table, vset) -> None:
    act = dict(ACTIVITY, s05="A")  # R2 = methyl: outside 'R2 is hydrogen'
    ladder, _ = sar.build_ladder(table, vset, act, ORDER)
    assert "s05" not in ladder.tier("species").species
    assert any(i.code == "SAR_SPECIES_OUTSIDE_TIER" and "s05" in i.refs for i in ladder.issues)


def test_no_activity_gives_broad_only(table, vset) -> None:
    ladder, _ = sar.build_ladder(table, vset, {}, ORDER)
    assert [t.name for t in ladder.tiers] == ["broad"]
    assert any(i.code == "SAR_NO_ACTIVITY" for i in ladder.issues)


def test_unknown_base_raises(table, vset) -> None:
    with pytest.raises(ValueError):
        sar.build_ladder(table, vset, ACTIVITY, ORDER, base="huge")


def test_deterministic(table, vset) -> None:
    a = sar.build_sar(table, vset, ACTIVITY, ORDER)
    b = sar.build_sar(table, vset, ACTIVITY, ORDER)
    assert sar.render_claims_text(a.claims) == sar.render_claims_text(b.claims)
    assert a.table.equals(b.table)


# ------------------------------------------------------------------------------------ claims
def test_every_dependent_claim_narrows_its_parent(result: sar.SarResult) -> None:
    claims = result.claims
    assert [c.number for c in claims] == list(range(2, 2 + len(claims)))
    assert claims[0].depends_on == [1]
    for prev, cur in zip(claims, claims[1:]):
        assert cur.depends_on == [prev.number]
        assert cur.text.startswith(f"The compound of claim {prev.number}, wherein ")
    # nesting of the effective classes = each rung inside the previous one
    tiers = result.ladder.class_tiers()
    for parent, child in zip(tiers, tiers[1:]):
        for var, classes in child.effective.items():
            assert all(any(vr.class_subsumes(p, c) for p in parent.effective[var]) for c in classes)


def test_claim_text(result: sar.SarResult) -> None:
    text = sar.render_claims_text(result.claims)
    assert "2. The compound of claim 1, wherein R2 is hydrogen; and R3 is halo." in text
    assert "R3 is {{group:*Cl}} or {{group:*F}}" in text
    assert "consisting of compound {{cmpd:s02}}, compound {{cmpd:s03}}" in text
    # no compound numbers, only placeholders; no digits outside placeholders and claim refs
    stripped = re.sub(r"\{\{[^}]*\}\}", "", text)
    stripped = re.sub(r"(^|\n\n)\d+\. |claim \d+|R\d", "", stripped)
    assert not re.search(r"\d", stripped)


def test_ladder_feeds_section_claims_without_narrowing_errors(result: sar.SarResult, vset) -> None:
    comps = [Compound(id=k, smiles=v) for k, v in SERIES.items()]
    ctx = sec.SectionContext(spec=vset.specs["broad"], compounds=comps, narrowings=result.ladder.to_narrowings())
    out = sec.claims(ctx)
    codes = {i.code for i in out.issues}
    assert not any(c.startswith("NARROWING") or c.startswith("CLAIM_") for c in codes), codes
    assert "wherein R2 is hydrogen; and R3 is halo" in out.claims[1].text
    assert out.claims[2].depends_on == [2]


def test_embodiments(result: sar.SarResult) -> None:
    emb = result.embodiments
    assert "In some preferred embodiments, R3 is halo." in emb
    assert "In some most preferred embodiments, R3 is {{group:*Cl}} or {{group:*F}}." in emb
    assert emb[-1].startswith("In some embodiments, the compound is selected from the group consisting of compound {{cmpd:s02}}")


# ------------------------------------------------------------------------------------ inactive in scope
def test_inactive_in_scope_detected(result: sar.SarResult) -> None:
    found = {f.compound_id: f for f in result.inactive_in_scope}
    assert set(found) == {"s01", "s06", "s09", "s14"}
    assert (found["s14"].variable, found["s14"].group) == ("R2", "c1cc([*:2])ccn1")
    assert found["s14"].candidates[0].n_worst_with_group == 1
    assert found["s09"].variable == "R3"
    assert all(i.code == "INACTIVE_IN_SCOPE" for i in result.issues if i.refs and i.refs[0] in found)
    assert "R2 = {{group:" in found["s14"].sentence()
    assert "R3 = hydrogen" in found["s01"].sentence()


def test_inactive_outside_scope_is_not_reported(table, vset) -> None:
    # narrow spec without the pyridyl -> s14 is not covered by it
    narrow = vset.specs["narrow"].model_copy(deep=True)
    narrow.variables["R2"].allowed = [c for c in narrow.variables["R2"].allowed if "ccn" not in (c.smarts or "")]
    found = {f.compound_id for f in sar.find_inactive_in_scope(table, narrow, ACTIVITY, ORDER)}
    assert "s14" not in found and "s09" in found


def test_single_category_gives_no_findings(table, vset) -> None:
    assert sar.find_inactive_in_scope(table, vset.specs["broad"], {k: "A" for k in ACTIVITY}, ["A"]) == []


# ------------------------------------------------------------------------------------ set01 end to end
def test_set01_usp1_ladder_and_inactive_compound_6() -> None:
    from pathlib import Path

    from patentgen.ingest import ingest_folder
    from patentgen.registry import assign_numbers, build_from_ingest

    root = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285" / "clean"
    ing = ingest_folder(root)
    reg = build_from_ingest(ing)
    assign_numbers(reg, "source")
    _, results = reg.attach(ing.syntheses, ing.results)
    bins = parse_bins_spec("A: <50; B: 50-1000; C: 1000-10000; D: >=10000", "usp1_ic50")
    act = sar.categories_from_binning(bin_results(results, bins), "usp1_ic50")
    assert len(act) == 12
    comps = [c for c in reg.compounds if c.smiles]
    res = mk.build_markush([Chem.MolFromSmiles(c.smiles) for c in comps], [c.id for c in comps])
    table = vr.table_from_decomposition(res.decomposition)
    out = sar.build_sar(table, vr.build_variants(table), act, sar.category_order(bins))
    num = {c.id: c.patent_number for c in reg.compounds}
    assert sorted(num[i] for i in out.ladder.tier("species").species) == [1, 10, 11]  # class A in Table 2
    assert [num[f.compound_id] for f in out.inactive_in_scope] == [6]               # the only class D example
    assert out.ladder.is_nested() == []
