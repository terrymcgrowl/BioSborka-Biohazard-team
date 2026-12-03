"""Tests for patentgen.markush.variants (task B2-3): narrow / medium / broad Markush variants + metrics.

Fixtures are the B1 ones: the hand-built 15-compound indazole series of tests/test_markush_core.py
(test data only, not a claim about real compounds) and the example SDF tests/data/ism_mols.sdf.
The LLM is never called for real: a scripted FakeProvider is used.
"""
from __future__ import annotations

import copy
import json
from pathlib import Path

import pandas as pd
import pytest
from rdkit import Chem

from patentgen import llm
from patentgen.markush import core as mk
from patentgen.markush import variants as vr

from test_markush_core import SERIES

DATA = Path(__file__).parent / "data"


# ------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def series_result() -> mk.MarkushResult:
    mols = [Chem.MolFromSmiles(s) for s in SERIES.values()]
    return mk.build_markush(mols, list(SERIES))


@pytest.fixture(scope="module")
def series_table(series_result: mk.MarkushResult) -> vr.RGroupTable:
    return vr.table_from_decomposition(series_result.decomposition)


@pytest.fixture(scope="module")
def series_set(series_table: vr.RGroupTable) -> vr.VariantSet:
    return vr.build_variants(series_table)


@pytest.fixture(scope="module")
def sdf_table() -> vr.RGroupTable:
    mols = [m for m in Chem.SDMolSupplier(str(DATA / "ism_mols.sdf")) if m is not None]
    res = mk.build_markush(mols, [f"ism{i + 1:02d}" for i in range(len(mols))])
    return vr.table_from_decomposition(res.decomposition)


def _labels(spec: mk.MarkushSpec, var: str) -> list[str]:
    return [c.label for c in spec.variables[var].allowed]


def _fake_client(tmp_path: Path, responses: list[str]) -> tuple[llm.LLMClient, llm.FakeProvider]:
    prov = llm.FakeProvider(responses)
    return llm.LLMClient(prov, "test-model", tmp_path), prov


# ------------------------------------------------------------------------------------ rules
def test_default_rules_load_and_validate() -> None:
    rules = vr.load_rules()
    assert vr.default_rules_path().exists()
    assert rules.min_distinct_groups_to_vary == 2
    assert rules.medium.size_rules["alkyl"].upper_buckets == [4, 6]
    assert "heteroaryl" in rules.broad.classes and "heteroaryl" in rules.ring_smarts


def test_rules_from_custom_file(tmp_path: Path) -> None:
    data = json.loads(vr.default_rules_path().read_text(encoding="utf-8"))
    data["medium"]["min_distinct_groups_to_generalize"] = 7
    p = tmp_path / "rules.json"
    p.write_text(json.dumps(data), encoding="utf-8")
    assert vr.load_rules(p).medium.min_distinct_groups_to_generalize == 7


def test_rules_reject_bad_smarts() -> None:
    data = json.loads(vr.default_rules_path().read_text(encoding="utf-8"))
    data["ring_smarts"]["aryl"] = "[#0]-[a;r6"
    with pytest.raises(ValueError):
        vr.VariantRules.model_validate(data)


def test_rules_reject_unknown_keys() -> None:
    data = json.loads(vr.default_rules_path().read_text(encoding="utf-8"))
    data["unexpected"] = 1
    with pytest.raises(ValueError):
        vr.VariantRules.model_validate(data)


# ------------------------------------------------------------------------------------ table
def test_table_from_decomposition(series_table: vr.RGroupTable, series_result: mk.MarkushResult) -> None:
    t = series_table
    assert t.positions == ["R1", "R2", "R3"]
    assert t.core_smarts == series_result.spec.core_smarts
    assert list(t.frame.index) == list(SERIES)
    assert {"smiles", "R1", "R2", "R3"} <= set(t.frame.columns)
    assert t.frame.loc["s02", "R1"] == "C[*:1]"
    assert t.closures == []


def test_table_from_frame_validation() -> None:
    with pytest.raises(ValueError):
        vr.table_from_frame("[#6]-[*:1]", pd.DataFrame({"smiles": [], "R1": []}))
    with pytest.raises(ValueError):  # no smiles column
        vr.table_from_frame("[#6]-[*:1]", pd.DataFrame({"R1": ["C[*:1]"]}, index=["a"]))
    with pytest.raises(ValueError):  # no R columns
        vr.table_from_frame("[#6]-[*:1]", pd.DataFrame({"smiles": ["CC"]}, index=["a"]))
    with pytest.raises(ValueError):  # duplicate compound ids
        vr.table_from_frame("[#6]-[*:1]", pd.DataFrame({"smiles": ["CC", "CC"], "R1": ["C[*:1]", "C[*:1]"]}, index=["a", "a"]))


# ------------------------------------------------------------------------------------ estimation helpers
def test_alkyl_radical_counts_are_computed() -> None:
    assert [vr.count_alkyl_radicals(n) for n in range(1, 8)] == [1, 1, 2, 4, 8, 17, 39]
    with pytest.raises(ValueError):
        vr.count_alkyl_radicals(0)


def test_estimate_class_size_exact_and_open() -> None:
    rules = vr.load_rules()
    S = mk.SubstituentClass
    assert vr.estimate_class_size(S(type="hydrogen"), rules) == (1, False)
    assert vr.estimate_class_size(S(type="halo"), rules) == (4, False)  # F, Cl, Br, I
    assert vr.estimate_class_size(S(type="alkyl", min_c=1, max_c=4), rules) == (1 + 1 + 2 + 4, False)
    assert vr.estimate_class_size(S(type="alkoxy", min_c=1, max_c=2), rules) == (2, False)
    assert vr.estimate_class_size(S(type="literal", smarts="*C"), rules) == (1, False)
    n, is_open = vr.estimate_class_size(S(type="alkyl", min_c=1, max_c=6, optionally_substituted=True), rules)
    assert is_open and n == 10 * 6 * 10
    n_small, open_small = vr.estimate_class_size(S(type="arylalkyl", min_c=7, max_c=7), rules)
    n_wide, open_wide = vr.estimate_class_size(S(type="arylalkyl", min_c=7, max_c=None, optionally_substituted=True), rules)
    assert open_small and open_wide and n_small < n_wide


def test_estimate_alkyl_above_cap_is_open() -> None:
    rules = vr.load_rules()
    n, is_open = vr.estimate_class_size(mk.SubstituentClass(type="alkyl", min_c=1, max_c=12), rules)
    assert is_open and n > 0


# ------------------------------------------------------------------------------------ subsumption
def test_class_subsumes_typed() -> None:
    S = mk.SubstituentClass
    assert vr.class_subsumes(S(type="alkyl", min_c=1, max_c=6, optionally_substituted=True), S(type="alkyl", min_c=1, max_c=4))
    assert not vr.class_subsumes(S(type="alkyl", min_c=1, max_c=4), S(type="alkyl", min_c=1, max_c=6))
    assert not vr.class_subsumes(S(type="alkyl", min_c=1, max_c=6), S(type="alkyl", min_c=1, max_c=4, optionally_substituted=True))
    assert not vr.class_subsumes(S(type="alkyl", min_c=1, max_c=6), S(type="alkoxy", min_c=1, max_c=2))
    # optionally substituted alkyl covers haloalkyl (rule of markush.core)
    assert vr.class_subsumes(S(type="alkyl", min_c=1, max_c=6, optionally_substituted=True), S(type="haloalkyl", min_c=1, max_c=1))
    assert not vr.class_subsumes(S(type="alkyl", min_c=1, max_c=6), S(type="haloalkyl", min_c=1, max_c=1))
    # open upper bound
    assert vr.class_subsumes(S(type="aryl", min_c=6, max_c=None, optionally_substituted=True), S(type="aryl", min_c=6, max_c=6))
    assert not vr.class_subsumes(S(type="aryl", min_c=6, max_c=8), S(type="aryl", min_c=6, max_c=None))


def test_class_subsumes_smarts_must_match() -> None:
    S = mk.SubstituentClass
    outer = S(type="heteroaryl", min_c=1, max_c=None, optionally_substituted=True, smarts="[#0]-[a;r5,r6]")
    assert vr.class_subsumes(outer, S(type="heteroaryl", min_c=5, max_c=5, smarts="[#0]-[a;r5,r6]"))
    assert not vr.class_subsumes(outer, S(type="heteroaryl", min_c=5, max_c=5))  # cannot prove the restriction
    assert vr.class_subsumes(S(type="heteroaryl", min_c=1, max_c=None, optionally_substituted=True), S(type="heteroaryl", min_c=5, max_c=5, smarts="[#0]-[a;r6]"))


def test_class_subsumes_literal_inner_uses_real_acceptance() -> None:
    S = mk.SubstituentClass
    methyl = S(type="literal", smarts="*C")
    assert vr.class_subsumes(S(type="alkyl", min_c=1, max_c=4), methyl)
    assert not vr.class_subsumes(S(type="alkoxy", min_c=1, max_c=4), methyl)
    assert vr.class_subsumes(methyl, methyl)
    assert not vr.class_subsumes(methyl, S(type="literal", smarts="*CC"))
    assert not vr.class_subsumes(methyl, S(type="alkyl", min_c=1, max_c=1))  # a class is not inside a single group
    assert not vr.class_subsumes(S(type="alkyl", min_c=1, max_c=4), S(type="literal", smarts=None))


# ------------------------------------------------------------------------------------ NARROW
def test_narrow_is_literals_of_observed_groups(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    narrow = series_set.specs["narrow"]
    assert narrow.core_smarts == series_table.core_smarts
    for pos in series_table.positions:
        allowed = narrow.variables[pos].allowed
        assert all(c.type in ("literal", "hydrogen") for c in allowed)
        distinct = {vr.group_key(v) for v in series_table.frame[pos]}
        assert len(allowed) == len(distinct)
    # R1 of the series: H, Me, Et, iPr, nPr, benzyl, cyclopropylmethyl, 2-hydroxypropyl
    assert len(narrow.variables["R1"].allowed) == 8
    assert "halo" not in _labels(narrow, "R1")


def test_narrow_does_not_cover_unobserved_group(series_set: vr.VariantSet) -> None:
    narrow = series_set.specs["narrow"]
    butyl = Chem.MolFromSmiles("CCCCn1ncc2cc(Cl)ccc12")  # n-butyl was never observed
    ok, reasons = mk.covers(narrow, butyl)
    assert not ok and reasons and reasons[0].startswith("R1")
    iodo = Chem.MolFromSmiles("Cn1ncc2cc(I)ccc12")  # iodine was never observed
    assert not mk.covers(narrow, iodo)[0]


# ------------------------------------------------------------------------------------ MEDIUM
def test_medium_generalizes_to_classes(series_set: vr.VariantSet) -> None:
    medium = series_set.specs["medium"]
    r1 = _labels(medium, "R1")
    assert "C1-4 alkyl" in r1  # Me, Et, iPr, nPr observed
    assert "hydrogen" in r1
    assert _labels(medium, "R3").count("halo") == 1  # F, Cl, Br -> halo
    assert "C1 alkyl" in _labels(medium, "R2")  # a single observed methyl is not generalized
    # medium covers a group that narrow does not: n-butyl and iodine
    assert mk.covers(medium, Chem.MolFromSmiles("CCCCn1ncc2cc(Cl)ccc12"))[0]
    assert mk.covers(medium, Chem.MolFromSmiles("Cn1ncc2cc(I)ccc12"))[0]
    # ...but not a pentyl chain or a non-halogen
    assert not mk.covers(medium, Chem.MolFromSmiles("CCCCCn1ncc2cc(Cl)ccc12"))[0]
    assert not mk.covers(medium, Chem.MolFromSmiles("Cn1ncc2cc(C#N)ccc12"))[0]


def test_medium_threshold_from_config(series_table: vr.RGroupTable) -> None:
    rules = vr.load_rules()
    rules.medium.min_distinct_groups_to_generalize = 10
    spec = vr.build_medium(series_table, rules)[0]
    r1 = _labels(spec, "R1")
    assert "C1-4 alkyl" not in r1 and "C1-3 alkyl" in r1  # observed range only


# ------------------------------------------------------------------------------------ BROAD
def test_broad_uses_wide_classes_at_varying_positions(series_set: vr.VariantSet) -> None:
    broad = series_set.specs["broad"]
    assert "C1-6 alkyl, optionally substituted" in _labels(broad, "R1")
    r2 = broad.variables["R2"].allowed
    assert {c.type for c in r2} >= {"aryl", "heteroaryl"}
    het = next(c for c in r2 if c.type == "heteroaryl")
    assert het.optionally_substituted and het.smarts == "[#0]-[a;r5,r6]"
    # glossary carries patent-style wording from the config
    assert "5-10 membered heteroaryl, optionally substituted" in broad.glossary["R2"]
    # a 6-carbon alkyl chain with a substituent is inside the broad class, not in medium
    probe = Chem.MolFromSmiles("OCCCCCCn1ncc2cc(Cl)ccc12")
    assert not mk.covers(series_set.specs["medium"], probe)[0]
    assert mk.covers(broad, Chem.MolFromSmiles("CCCCCCn1ncc2cc(Cl)ccc12"))[0]


def test_broad_keeps_non_varying_position_narrow(series_table: vr.RGroupTable) -> None:
    ids = [i for i in series_table.frame.index if series_table.frame.loc[i, "R2"] == "[H][*:2]"]
    assert 2 < len(ids) < len(series_table.frame)
    sub = vr.table_from_frame(series_table.core_smarts, series_table.frame.loc[ids])
    res = vr.build_variants(sub)
    for name in ("narrow", "medium", "broad"):
        assert _labels(res.specs[name], "R2") == ["hydrogen"]
    assert res.metrics["broad"].coverage == 1.0


def test_ring_restriction_dropped_when_an_observed_group_violates_it() -> None:
    # a 9-membered carbocycle violates the C3-8 ring-size restriction of the cycloalkyl rule
    frame = pd.DataFrame(
        {"smiles": ["CC", "CC"], "R1": ["[*:1]C1CCCCCCCC1", "[*:1]C1CCCCC1"]}, index=["big", "ok"]
    )
    rules = vr.load_rules()
    issues: list = []
    obs = vr.observations(frame, "R1", issues)
    assert [o.cls.type for o in obs] == ["cycloalkyl", "cycloalkyl"]
    assert vr.ring_smarts_for("cycloalkyl", obs, rules, "R1", issues) is None
    assert any(i.code == "RING_RESTRICTION_DROPPED" and i.severity == "warning" for i in issues)
    issues2: list = []
    assert vr.ring_smarts_for("cycloalkyl", obs[1:], rules, "R1", issues2) == rules.ring_smarts["cycloalkyl"]
    assert issues2 == []
    assert vr.ring_smarts_for("alkyl", obs, rules, "R1", issues2) is None  # no restriction configured


def test_observations_report_missing_groups() -> None:
    frame = pd.DataFrame({"smiles": ["CC", "CC"], "R1": ["C[*:1]", None]}, index=["a", "b"])
    issues: list = []
    obs = vr.observations(frame, "R1", issues)
    assert [o.compound_id for o in obs] == ["a"]
    assert [(i.code, i.severity) for i in issues] == [("MISSING_GROUP", "warning")]


# ------------------------------------------------------------------------------------ metrics: coverage
def test_coverage_is_total_for_every_variant(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    n = len(series_table.frame)
    for name in ("narrow", "medium", "broad"):
        m = series_set.metrics[name]
        assert m.n_input == n and m.n_covered == n and m.coverage == 1.0 and m.uncovered == {}
        assert not [i for i in m.issues if i.severity == "error"]
    # independent re-check straight from the SMILES, not through the metrics code
    for name, spec in series_set.specs.items():
        for cid, smi in series_table.frame["smiles"].items():
            ok, reasons = mk.covers(spec, Chem.MolFromSmiles(smi), cid)
            assert ok, (name, cid, reasons)


def test_coverage_loss_is_reported_not_raised(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    spec = copy.deepcopy(series_set.specs["medium"])
    spec.variables["R1"].allowed = [c for c in spec.variables["R1"].allowed if c.label != "C1-4 alkyl"]
    m = vr.evaluate_variant("medium", spec, series_table, vr.load_rules())
    assert m.coverage < 1.0 and m.n_covered < m.n_input
    assert m.uncovered and all(isinstance(v, list) and v for v in m.uncovered.values())
    assert any(i.code == "COVERAGE_LOSS" and i.severity == "error" for i in m.issues)
    assert "s02" in m.uncovered  # methyl at R1 is no longer allowed


# ------------------------------------------------------------------------------------ metrics: size
def test_estimates_are_ordered_and_narrow_is_exact(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    est = {k: v.est_compounds for k, v in series_set.metrics.items()}
    assert est["narrow"] < est["medium"] < est["broad"]
    expected = 1
    for pos in series_table.positions:
        expected *= len({vr.group_key(v) for v in series_table.frame[pos]})
    assert est["narrow"] == expected == 8 * 5 * 7  # distinct groups per position of the series (R1, R2, R3)
    assert series_set.metrics["narrow"].est_open_classes == 0
    assert series_set.metrics["broad"].est_open_classes > series_set.metrics["medium"].est_open_classes - 1


def test_estimate_not_monotone_would_be_flagged(series_set: vr.VariantSet) -> None:
    issues = vr.check_estimate_order(
        {"narrow": 10, "medium": 5, "broad": 20}
    )
    assert [i.code for i in issues] == ["ESTIMATE_NOT_MONOTONE"] and issues[0].severity == "warning"
    assert vr.check_estimate_order({k: v.est_compounds for k, v in series_set.metrics.items()}) == []


# ------------------------------------------------------------------------------------ metrics: support
def test_support_is_complete_by_default(series_set: vr.VariantSet) -> None:
    for m in series_set.metrics.values():
        assert m.support_share == 1.0 and m.weak_classes == [] and m.n_supported == m.n_classes
        assert all(cs.n_examples >= 1 and cs.compound_ids for cs in m.class_support)
    c14 = next(cs for cs in series_set.metrics["medium"].class_support if cs.variable == "R1" and cs.label == "C1-4 alkyl")
    assert set(c14.compound_ids) == {"s02", "s03", "s04", "s05", "s08", "s11", "s12", "s13", "s14", "s15"}
    assert not c14.weak


def test_support_matches_covers_probe(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    """The fast per-class support count must agree with the authoritative covers() on a probe spec."""
    medium = series_set.specs["medium"]
    for cs in series_set.metrics["medium"].class_support:
        cls = next(c for c in medium.variables[cs.variable].allowed if c.label == cs.label)
        probe = copy.deepcopy(medium)
        probe.variables[cs.variable].allowed = [cls]
        hit = {cid for cid, smi in series_table.frame["smiles"].items() if mk.covers(probe, Chem.MolFromSmiles(smi), cid)[0]}
        assert hit == set(cs.compound_ids), (cs.variable, cs.label)


def test_weak_class_is_flagged(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    spec = copy.deepcopy(series_set.specs["medium"])
    spec.variables["R1"].allowed.append(mk.SubstituentClass(type="alkoxy", min_c=1, max_c=2))
    m = vr.evaluate_variant("medium", spec, series_table, vr.load_rules())
    assert m.coverage == 1.0
    assert m.n_supported == m.n_classes - 1
    assert m.support_share == pytest.approx((m.n_classes - 1) / m.n_classes)
    assert m.weak_classes == ["R1: C1-2 alkoxy"]
    assert [cs for cs in m.class_support if cs.weak][0].n_examples == 0


def test_companion_classes_make_broad_weakly_supported(series_table: vr.RGroupTable) -> None:
    rules = vr.load_rules()
    rules.broad.companions = {"alkyl": [vr.ClassSpec(type="hydroxy")]}
    res = vr.build_variants(series_table, rules)
    broad = res.metrics["broad"]
    assert "R1: hydroxy" in broad.weak_classes and "R2: hydroxy" in broad.weak_classes
    assert broad.support_share < 1.0 and res.metrics["narrow"].support_share == 1.0
    assert res.nesting.ok  # extra broad classes do not break nesting
    assert "weak" in res.summary.lower() and "R1: hydroxy" in res.summary


# ------------------------------------------------------------------------------------ nesting
def test_nesting_holds(series_set: vr.VariantSet) -> None:
    n = series_set.nesting
    assert n.narrow_in_medium and n.medium_in_broad and n.ok and n.violations == []


def test_nesting_violation_detected(series_set: vr.VariantSet) -> None:
    broad = copy.deepcopy(series_set.specs["broad"])
    broad.variables["R1"].allowed = [c for c in broad.variables["R1"].allowed if c.type != "alkyl"]
    rep = vr.check_nesting(series_set.specs["narrow"], series_set.specs["medium"], broad)
    assert not rep.medium_in_broad and not rep.ok
    assert rep.narrow_in_medium
    assert any(v.startswith("medium not in broad: R1") for v in rep.violations)
    medium = copy.deepcopy(series_set.specs["medium"])
    medium.variables["R3"].allowed = [c for c in medium.variables["R3"].allowed if c.type != "halo"]
    rep2 = vr.check_nesting(series_set.specs["narrow"], medium, series_set.specs["broad"])
    assert not rep2.narrow_in_medium and any("narrow not in medium: R3" in v for v in rep2.violations)


def test_nesting_checks_core_and_closures(series_set: vr.VariantSet) -> None:
    other = copy.deepcopy(series_set.specs["broad"])
    other.core_smarts = "[#6]-[*:1]"
    rep = vr.check_nesting(series_set.specs["narrow"], series_set.specs["medium"], other)
    assert not rep.ok and any("core" in v for v in rep.violations)


# ------------------------------------------------------------------------------------ comparison + summary
def test_comparison_table(series_set: vr.VariantSet) -> None:
    df = series_set.comparison
    assert isinstance(df, pd.DataFrame)
    assert list(df.index) == ["narrow", "medium", "broad"]
    for col in ("n_input", "n_covered", "coverage", "est_covered_compounds", "breadth_vs_narrow",
                "example_density", "n_classes", "n_supported_classes", "support_share", "n_weak_classes", "weak_classes", "nested_in_next"):
        assert col in df.columns, col
    assert (df["coverage"] == 1.0).all()
    assert df.loc["narrow", "breadth_vs_narrow"] == 1.0
    assert df.loc["medium", "breadth_vs_narrow"] > 1.0 and df.loc["broad", "breadth_vs_narrow"] > df.loc["medium", "breadth_vs_narrow"]
    assert bool(df.loc["narrow", "nested_in_next"]) and bool(df.loc["medium", "nested_in_next"])
    assert pd.isna(df.loc["broad", "nested_in_next"]) or df.loc["broad", "nested_in_next"] is None


def test_support_table(series_set: vr.VariantSet) -> None:
    df = series_set.support
    assert {"variant", "variable", "class", "n_examples", "compound_ids", "weak"} <= set(df.columns)
    assert set(df["variant"]) == {"narrow", "medium", "broad"}
    assert len(df) == sum(m.n_classes for m in series_set.metrics.values())


def test_summary_is_plain_language_and_deterministic(series_set: vr.VariantSet, series_table: vr.RGroupTable) -> None:
    s = series_set.summary
    assert s == vr.summarize_tradeoff(series_set.metrics, series_set.nesting)
    for word in ("narrow", "medium", "broad", "100%", str(len(series_table.frame))):
        assert word in s
    assert "nested" in s.lower()
    assert "{" not in s and "}" not in s
    m = series_set.metrics
    assert m["narrow"].example_density == pytest.approx(len(series_table.frame) / m["narrow"].est_compounds)
    assert m["narrow"].example_density > m["medium"].example_density > m["broad"].example_density
    assert "exemplified" in s
    assert "35,844,455.0" not in s  # no float-formatted counts
    assert "{" not in s and "}" not in s  # no template leftovers


def test_narrow_glossary_lists_groups_without_prefix(series_set: vr.VariantSet) -> None:
    g = series_set.specs["narrow"].glossary["R3"]
    assert g.startswith("hydrogen") and "*Cl" in g and "group " not in g


def test_everything_non_varying_gives_identical_variants(series_table: vr.RGroupTable) -> None:
    rules = vr.load_rules()
    rules.min_distinct_groups_to_vary = 1000
    res = vr.build_variants(series_table, rules)
    narrow = res.specs["narrow"].model_dump()
    assert res.specs["medium"].model_dump() == narrow and res.specs["broad"].model_dump() == narrow
    assert res.metrics["narrow"].est_compounds == res.metrics["broad"].est_compounds


# ------------------------------------------------------------------------------------ LLM proposals
def _proposal(**kw: object) -> dict:
    base = {"variable": "R1", "type": "alkyl", "min_c": 1, "max_c": 6, "optionally_substituted": False,
            "replaces": [], "rationale": "test"}
    base.update(kw)
    return base


def test_llm_not_called_by_default(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    client, prov = _fake_client(tmp_path, [])
    res = vr.build_variants(series_table, client=client)
    assert prov.calls == [] and res.proposals == []


def test_llm_accepted_proposal_widens_medium(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    reply = json.dumps({"proposals": [_proposal(replaces=["C1-4 alkyl"])]})
    client, prov = _fake_client(tmp_path, [reply])
    res = vr.build_variants(series_table, use_llm=True, client=client)
    assert len(prov.calls) == 1
    # only structured data is sent to the model
    sent = prov.calls[0][-1]["content"]
    assert "C1-4 alkyl" in sent and "R1" in sent and "github" not in sent.lower()
    assert [p.accepted for p in res.proposals] == [True]
    r1 = _labels(res.specs["medium"], "R1")
    assert "C1-6 alkyl" in r1 and "C1-4 alkyl" not in r1
    assert res.metrics["medium"].coverage == 1.0 and res.nesting.ok


def test_llm_rejects_unknown_variable_type_class_and_broad_overflow(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    reply = json.dumps({"proposals": [
        _proposal(variable="R9"),
        _proposal(type="not_a_type"),
        _proposal(replaces=["no such class"]),
        _proposal(type="alkoxy", min_c=1, max_c=2),         # not inside any broad class of R1
        _proposal(type="alkyl", min_c=1, max_c=8),          # wider than the broad C1-6 alkyl
    ]})
    client, _ = _fake_client(tmp_path, [reply])
    base = vr.build_variants(series_table)
    res = vr.build_variants(series_table, use_llm=True, client=client)
    assert [p.accepted for p in res.proposals] == [False] * 5
    reasons = " | ".join(p.reason for p in res.proposals).lower()
    for part in ("unknown variable", "unknown class type", "no such class", "broad"):
        assert part in reasons, part
    assert res.specs["medium"].model_dump() == base.specs["medium"].model_dump()  # nothing changed


def test_llm_rejects_proposal_that_loses_coverage(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    reply = json.dumps({"proposals": [_proposal(min_c=5, max_c=6, replaces=["C1-4 alkyl"])]})
    client, _ = _fake_client(tmp_path, [reply])
    base = vr.build_variants(series_table)
    res = vr.build_variants(series_table, use_llm=True, client=client)
    assert [p.accepted for p in res.proposals] == [False]
    assert "coverage" in res.proposals[0].reason.lower() and "s02" in res.proposals[0].reason
    assert res.metrics["medium"].coverage == 1.0
    assert res.specs["medium"].model_dump() == base.specs["medium"].model_dump()


def test_llm_proposal_without_example_is_weakly_supported(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    reply = json.dumps({"proposals": [_proposal(min_c=5, max_c=6)]})  # added, nothing replaced
    client, _ = _fake_client(tmp_path, [reply])
    res = vr.build_variants(series_table, use_llm=True, client=client)
    assert [p.accepted for p in res.proposals] == [True]
    assert "R1: C5-6 alkyl" in res.metrics["medium"].weak_classes
    assert res.metrics["medium"].support_share < 1.0
    assert res.metrics["medium"].coverage == 1.0


def test_llm_failure_degrades_gracefully(series_table: vr.RGroupTable, tmp_path: Path) -> None:
    client, _ = _fake_client(tmp_path, ["not json"] * 5)
    base = vr.build_variants(series_table)
    res = vr.build_variants(series_table, use_llm=True, client=client)
    assert any(i.code == "LLM_FAILED" and i.severity == "warning" for i in res.issues)
    assert res.proposals == []
    assert res.specs["medium"].model_dump() == base.specs["medium"].model_dump()


def test_llm_without_configuration_degrades_gracefully(series_table: vr.RGroupTable, monkeypatch: pytest.MonkeyPatch) -> None:
    from patentgen.llm import LLM_ENV_KEYS
    for k in LLM_ENV_KEYS:
        monkeypatch.delenv(k, raising=False)
    res = vr.build_variants(series_table, use_llm=True)
    assert any(i.code == "LLM_FAILED" for i in res.issues)
    assert res.metrics["medium"].coverage == 1.0


# ------------------------------------------------------------------------------------ example SDF of the project
def test_example_sdf_variants(sdf_table: vr.RGroupTable) -> None:
    assert sdf_table.positions == ["R1"] and len(sdf_table.frame) == 15
    res = vr.build_variants(sdf_table)
    for name in ("narrow", "medium", "broad"):
        assert res.metrics[name].coverage == 1.0, name
    assert len(res.specs["narrow"].variables["R1"].allowed) == 15
    assert _labels(res.specs["medium"], "R1") == ["C17-21 heteroaryl, optionally substituted"]
    broad_r1 = res.specs["broad"].variables["R1"].allowed
    assert [c.type for c in broad_r1] == ["heteroaryl"] and broad_r1[0].smarts == "[#0]-[a;r5,r6]"
    assert res.nesting.ok
    est = [res.metrics[k].est_compounds for k in ("narrow", "medium", "broad")]
    assert est[0] == 15 and est[0] < est[1] <= est[2]
    assert res.metrics["broad"].support_share == 1.0


def test_example_sdf_unobserved_heteroaryl_is_in_medium_and_broad_not_narrow(sdf_table: vr.RGroupTable) -> None:
    res = vr.build_variants(sdf_table)
    # a pyrazolo[3,4-b]pyridine at the variable position: not among the 15 observed heteroaryls
    probe = Chem.MolFromSmiles(
        "COc1ncnc(C2CC2)c1-c1ccc2cnn(Cc3ccc(-n4nc(C(F)(F)F)cc4C)cc3)c2n1"
    )
    assert probe is not None
    assert not mk.covers(res.specs["narrow"], probe)[0]
    assert mk.covers(res.specs["medium"], probe)[0]
    assert mk.covers(res.specs["broad"], probe)[0]


def test_narrow_covers_symmetric_positions_on_set02() -> None:
    """Bug B2: on set02 the two meta positions of the phenyl are symmetric; covers() must try both labellings."""
    sdf = Path(__file__).resolve().parents[1] / "data/set02_chembl3638592/clean/inputs/structures.sdf"
    mols = [m for m in Chem.SDMolSupplier(str(sdf)) if m is not None]
    res = mk.build_markush(mols, [f"c{i}" for i in range(len(mols))])
    vs = vr.build_variants(vr.table_from_decomposition(res.decomposition))
    assert {k: m.coverage for k, m in vs.metrics.items()} == {"narrow": 1.0, "medium": 1.0, "broad": 1.0}
