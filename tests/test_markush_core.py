"""Tests for patentgen.markush.core (task B1). No LLM involved.

The hand-built series is a set of 15 substituted indazoles written for the test only
(it is not a claim about any real compound). A second group of tests runs the same
pipeline on the example SDF of the project (tests/data/ism_mols.sdf, copy of the original).
"""
from __future__ import annotations

from pathlib import Path

import pytest
from rdkit import Chem

from patentgen.markush import core as mk

DATA = Path(__file__).parent / "data"

# 15 indazoles: [R1 on N1] [R3 on C3] [R2 on C5]. Every variable position carries H somewhere.
SERIES: dict[str, str] = {
    "s01": "c1ccc2[nH]ncc2c1",                       # all H
    "s02": "Cn1ncc2cc(Cl)ccc12",                      # Me, Cl
    "s03": "CCn1ncc2cc(F)ccc12",                      # Et, F
    "s04": "CC(C)n1ncc2cc(Br)ccc12",                  # iPr, Br
    "s05": "Cn1nc(C)c2cc(OC)ccc12",                   # Me, 3-Me, OMe
    "s06": "c1ccc(Cn2ncc3cc(C(F)(F)F)ccc32)cc1",      # benzyl, CF3
    "s07": "C[C@H](O)Cn1ncc2cc(Cl)ccc12",             # chiral hydroxypropyl (heteroalkyl)
    "s08": "Cn1nc(-c2ccccc2)c2cc(Cl)ccc12",           # 3-phenyl
    "s09": "[nH]1nc(C)c2cc(C)ccc12",                  # NH, 3-Me, 5-Me
    "s10": "C1CC1Cn1ncc2cc(F)ccc12",                  # cyclopropylmethyl
    "s11": "Cn1nc(C#N)c2cc(Cl)ccc12",                 # 3-CN
    "s12": "Cn1ncc2cc(OC)ccc12",                      # OMe
    "s13": "CCCn1ncc2cc(Cl)ccc12",                    # propyl
    "s14": "Cn1nc(-c2ccncc2)c2cc(F)ccc12",            # 3-pyridyl
    "s15": "CC(C)n1nc(C)c2cc(Br)ccc12",               # iPr, 3-Me, Br
}


def _mols(d: dict[str, str]) -> tuple[list[Chem.Mol], list[str]]:
    return [Chem.MolFromSmiles(s) for s in d.values()], list(d)


@pytest.fixture(scope="module")
def built() -> mk.MarkushResult:
    mols, ids = _mols(SERIES)
    return mk.build_markush(mols, ids)


# ----------------------------------------------------------------------------- standardize
def test_standardize_strips_salt() -> None:
    m = Chem.MolFromSmiles("Cn1ncc2cc(Cl)ccc12.Cl")
    std, issues = mk.standardize_mol(m, "x")
    assert Chem.MolToSmiles(std) == Chem.MolToSmiles(Chem.MolFromSmiles("Cn1ncc2cc(Cl)ccc12"))
    assert any(i.code == "SALT_STRIPPED" and i.severity == "info" for i in issues)


def test_standardize_sodium_carboxylate_neutralised() -> None:
    m = Chem.MolFromSmiles("[Na+].CC(=O)[O-]")
    std, _ = mk.standardize_mol(m)
    assert Chem.MolToSmiles(std) == "CC(=O)O"


def test_standardize_canonical_tautomer_same_for_pyridone_pair() -> None:
    a, _ = mk.standardize_mol(Chem.MolFromSmiles("Oc1ccccn1"))
    b, _ = mk.standardize_mol(Chem.MolFromSmiles("O=c1cccc[nH]1"))
    assert Chem.MolToSmiles(a) == Chem.MolToSmiles(b)


def test_standardize_tautomer_can_be_switched_off() -> None:
    a, _ = mk.standardize_mol(Chem.MolFromSmiles("Oc1ccccn1"), canonical_tautomer=False)
    assert Chem.MolToSmiles(a) == "Oc1ccccn1"


def test_standardize_stereo_removed_and_reported() -> None:
    r, ir = mk.standardize_mol(Chem.MolFromSmiles("C[C@H](O)CCl"))
    s, _ = mk.standardize_mol(Chem.MolFromSmiles("C[C@@H](O)CCl"))
    assert Chem.MolToSmiles(r) == Chem.MolToSmiles(s) == "CC(O)CCl"
    assert any(i.code == "STEREO_IGNORED" for i in ir)


def test_standardize_does_not_modify_input() -> None:
    m = Chem.MolFromSmiles("C[C@H](O)CCl.Cl")
    before = Chem.MolToSmiles(m)
    mk.standardize_mol(m)
    assert Chem.MolToSmiles(m) == before


def test_prepare_series_reports_missing_molecule() -> None:
    mols, issues = mk.prepare_series([Chem.MolFromSmiles("CCO"), None], ["a", "b"])[0::2]
    assert mols[1] is None
    assert any(i.severity == "error" and "b" in i.refs for i in issues)


# ----------------------------------------------------------------------------- classify_group
@pytest.mark.parametrize(
    "frag, typ, n_c, subst",
    [
        ("[H][*:1]", "hydrogen", 0, False),
        ("Cl[*:2]", "halo", 0, False),
        ("F[*]", "halo", 0, False),
        ("C[*:1]", "alkyl", 1, False),
        ("CC(C)[*:1]", "alkyl", 3, False),
        ("FC(F)(F)[*:1]", "haloalkyl", 1, False),
        ("C=C[*:1]", "alkenyl", 2, False),
        ("C#C[*:1]", "alkynyl", 2, False),
        ("CC(O)C[*:1]", "heteroalkyl", 3, False),
        ("OC[*:1]", "heteroalkyl", 1, False),
        ("C1CC1[*:1]", "cycloalkyl", 3, False),
        ("CC1CC1[*:1]", "cycloalkyl", 4, True),
        ("c1ccccc1[*:1]", "aryl", 6, False),
        ("Cc1ccccc1[*:1]", "aryl", 7, True),
        ("c1ccncc1[*:1]", "heteroaryl", 5, False),
        ("Cc1cc(C(F)(F)F)nn1[*:1]", "heteroaryl", 5, True),
        ("C1CCNCC1[*:1]", "heterocycloalkyl", 5, False),
        ("c1ccc2ncccc2c1[*:1]", "heteroaryl", 9, False),       # quinoline attached at benzo ring
        ("c1ccc2ccccc2c1[*:1]", "aryl", 10, False),
        ("c1ccccc1C[*:1]", "arylalkyl", 7, False),
        ("c1ccc(-c2ccccc2)cc1C[*:1]", "arylalkyl", 13, True),
        ("c1ccncc1C[*:1]", "heteroarylalkyl", 6, False),
        ("C1CC1C[*:1]", "cycloalkylalkyl", 4, False),
        ("O[*:1]", "hydroxy", 0, False),
        ("O=[*:1]", "oxo", 0, False),
        ("S=[*:1]", "thioxo", 0, False),
        ("N#C[*:1]", "cyano", 1, False),
        ("O=[N+]([O-])[*:1]", "nitro", 0, False),
        ("N[*:1]", "amino", 0, False),
        ("CN(C)[*:1]", "amino", 2, False),
        ("CO[*:1]", "alkoxy", 1, False),
        ("FC(F)(F)O[*:1]", "alkoxy", 1, True),
        ("CCO[*:1]", "alkoxy", 2, False),
        ("c1ccccc1O[*:1]", "aryloxy", 6, False),
        ("CS[*:1]", "sulfanyl", 1, False),
        ("CS(=O)(=O)[*:1]", "sulfonyl", 1, False),
        ("COC(=O)[*:1]", "carboxy", 2, False),
        ("CC(=O)[*:1]", "acyl", 2, False),
        ("CNC(=O)[*:1]", "carbamoyl", 2, False),
        ("CC(=O)N[*:1]", "other", 2, False),
        ("C1CC1([*:1])[*:2]", "closure", 3, False),
    ],
)
def test_classify_group(frag: str, typ: str, n_c: int, subst: bool) -> None:
    cls = mk.classify_group(frag)
    assert cls.type == typ
    assert (cls.min_c, cls.max_c) == (n_c, n_c)
    assert cls.optionally_substituted is subst


def test_classify_group_accepts_mol_and_ignores_stereo() -> None:
    a = mk.classify_group(Chem.MolFromSmiles("C[C@H](O)C[*:1]"))
    assert a.type == "heteroalkyl" and a.min_c == 3


def test_classify_group_without_attachment_raises() -> None:
    with pytest.raises(ValueError):
        mk.classify_group("CCC")
    with pytest.raises(ValueError):
        mk.classify_group("not a smiles ((")


def test_other_group_gets_literal_smarts() -> None:
    cls = mk.classify_group("CC(=O)N[*:1]")
    assert cls.type == "other" and cls.smarts


def test_substituent_class_label_and_validation() -> None:
    assert mk.SubstituentClass(type="alkyl", min_c=1, max_c=6).label == "C1-6 alkyl"
    assert mk.SubstituentClass(type="alkyl", min_c=1, max_c=1).label == "C1 alkyl"
    assert mk.SubstituentClass(type="aryl", min_c=6, max_c=9, optionally_substituted=True).label == (
        "C6-9 aryl, optionally substituted"
    )
    assert mk.SubstituentClass(type="halo").label == "halo"
    with pytest.raises(ValueError):
        mk.SubstituentClass(type="alkyl", min_c=5, max_c=2)


# ----------------------------------------------------------------------------- core search
def test_common_core_is_indazole_and_matches_all() -> None:
    mols, _ = _mols(SERIES)
    core = mk.find_common_core(mols)
    assert not core.canceled
    assert core.num_atoms == 9
    q = Chem.MolFromSmarts(core.smarts)
    assert all(m.HasSubstructMatch(q) for m in mols)


def test_common_core_uses_ring_constraints() -> None:
    # without completeRingsOnly an MCS could cut a ring; here every core ring must be whole
    mols, _ = _mols(SERIES)
    core = mk.find_common_core(mols)
    q = Chem.MolFromSmarts(core.smarts)
    assert q.GetNumAtoms() == 9
    # a 5-ring and a 6-ring: 9 atoms, 10 bonds
    assert core.num_bonds == 10


def test_common_core_needs_two_molecules() -> None:
    with pytest.raises(ValueError):
        mk.find_common_core([Chem.MolFromSmiles("CCO")])


def test_core_search_with_no_common_core_reports_empty() -> None:
    core = mk.find_common_core([Chem.MolFromSmiles("CCCC"), Chem.MolFromSmiles("c1ccccc1")])
    assert core.num_atoms == 0 and core.smarts == ""


# ----------------------------------------------------------------------------- decomposition
def test_decomposition_covers_all_molecules(built: mk.MarkushResult) -> None:
    d = built.decomposition
    assert d.unmatched == []
    assert [r.compound_id for r in d.rows] == list(SERIES)
    assert d.positions == ["R1", "R2", "R3"]
    for r in d.rows:
        assert set(r.groups) == set(d.positions)  # H is reported, never missing


def test_core_smarts_has_attachment_points(built: mk.MarkushResult) -> None:
    q = Chem.MolFromSmarts(built.decomposition.core_smarts)
    maps = sorted(a.GetAtomMapNum() for a in q.GetAtoms() if a.GetAtomicNum() == 0)
    assert maps == [1, 2, 3]
    assert built.spec.core_smarts == built.decomposition.core_smarts


def _by_id(built: mk.MarkushResult) -> dict[str, dict[str, str]]:
    return {r.compound_id: r.groups for r in built.decomposition.rows}


def test_r_groups_per_compound_are_right(built: mk.MarkushResult) -> None:
    """Spot-check against the SMILES the series was written from. Position names are RGD's,
    so we identify positions by what the first compound's substituents are."""
    g = _by_id(built)
    s = {k: {p: mk.classify_group(f) for p, f in v.items()} for k, v in g.items()}
    # compound s01 is all-H
    assert all(c.type == "hydrogen" for c in s["s01"].values())
    # s06: one benzyl (arylalkyl), one CF3 (haloalkyl), one H
    assert sorted(c.type for c in s["s06"].values()) == ["arylalkyl", "haloalkyl", "hydrogen"]
    # s14: Me, pyridyl, F
    assert sorted(c.type for c in s["s14"].values()) == ["alkyl", "halo", "heteroaryl"]
    # s05: Me (N1), Me (C3), OMe (C5)
    assert sorted(c.type for c in s["s05"].values()) == ["alkoxy", "alkyl", "alkyl"]
    # the same position always holds the same kind of ring atom: N1 groups never mix with C5 groups
    pos_of_cl = {p for k in ("s02", "s07", "s08", "s11", "s13") for p, c in s[k].items() if c.type == "halo"}
    assert len(pos_of_cl) == 1


def test_groups_are_canonical_smiles_with_hydrogen_kept(built: mk.MarkushResult) -> None:
    g = _by_id(built)["s01"]
    assert set(g.values()) == {"[H][*:1]", "[H][*:2]", "[H][*:3]"}


def test_unmatched_molecule_reported_not_raised() -> None:
    mols, ids = _mols(SERIES)
    d = mk.decompose(mols, core=mk.find_common_core(mols), ids=ids)
    other = Chem.MolFromSmiles("c1ccc2occc2c1")
    d2 = mk.decompose(mols + [other], core=d.core_query_smarts, ids=ids + ["benzofuran"])
    assert d2.unmatched == ["benzofuran"]
    assert any(i.severity in ("warning", "error") and "benzofuran" in i.refs for i in d2.issues)


def test_decomposition_is_stable_under_salts_and_tautomer_input() -> None:
    mols, ids = _mols(SERIES)
    salty = Chem.MolFromSmiles(SERIES["s02"] + ".Cl")
    mols2 = list(mols)
    mols2[1] = salty
    d = mk.decompose(mols2, ids=ids)
    assert d.unmatched == []
    assert any(i.code == "SALT_STRIPPED" for i in d.issues)


# ----------------------------------------------------------------------------- spec
def test_spec_variables_and_classes(built: mk.MarkushResult) -> None:
    spec = built.spec
    assert set(spec.variables) == {"R1", "R2", "R3"}
    labels = {n: {c.label for c in v.allowed} for n, v in spec.variables.items()}
    # find the N1 variable: the one that allows arylalkyl (benzyl)
    n1 = next(n for n, v in spec.variables.items() if any(c.type == "arylalkyl" for c in v.allowed))
    c5 = next(n for n, v in spec.variables.items() if any(c.type == "halo" for c in v.allowed))
    c3 = next(n for n, v in spec.variables.items() if any(c.type == "cyano" for c in v.allowed))
    assert len({n1, c5, c3}) == 3
    assert {"hydrogen", "C1-3 alkyl", "C3 heteroalkyl"} <= labels[n1]
    assert any(c.type == "hydrogen" for c in spec.variables[n1].allowed)
    a_n1 = {c.type: c for c in spec.variables[n1].allowed}
    assert (a_n1["alkyl"].min_c, a_n1["alkyl"].max_c) == (1, 3)
    assert a_n1["cycloalkylalkyl"].min_c == 4
    a_c3 = {c.type: c for c in spec.variables[c3].allowed}
    assert a_c3["aryl"].min_c == 6 and a_c3["heteroaryl"].min_c == 5
    a_c5 = {c.type: c for c in spec.variables[c5].allowed}
    assert {"halo", "alkyl", "alkoxy", "haloalkyl", "hydrogen"} == set(a_c5)


def test_spec_has_glossary_without_llm(built: mk.MarkushResult) -> None:
    for name in built.spec.variables:
        assert built.spec.glossary[name]
        assert "halo" in built.spec.glossary[name] or "hydrogen" in built.spec.glossary[name]


def test_spec_json_roundtrip(built: mk.MarkushResult) -> None:
    again = mk.MarkushSpec.model_validate_json(built.spec.model_dump_json())
    assert again == built.spec


def test_spec_validation_rejects_unknown_closure_variable() -> None:
    with pytest.raises(ValueError):
        mk.MarkushSpec(core_smarts="[#6]", variables={}, closures=[mk.Closure(variables=["R1", "R2"])])


# ----------------------------------------------------------------------------- covers
def test_every_input_molecule_is_covered(built: mk.MarkushResult) -> None:
    for sid, smi in SERIES.items():
        ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles(smi), ref=sid)
        assert ok, (sid, reasons)
        assert reasons == []


def test_enantiomer_and_salt_and_tautomer_forms_are_covered(built: mk.MarkushResult) -> None:
    for smi in (
        "C[C@@H](O)Cn1ncc2cc(Cl)ccc12",   # other enantiomer of s07
        "Cn1ncc2cc(Cl)ccc12.Cl",          # salt of s02
        "c1ccc2n[nH]cc2c1",               # other NH tautomer of s01
    ):
        ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles(smi))
        assert ok, (smi, reasons)


def test_new_molecule_within_series_ranges_is_covered(built: mk.MarkushResult) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("CCn1nc(C)c2cc(Cl)ccc12"))
    assert ok, reasons


def test_extra_group_with_disallowed_class_is_rejected_with_variable_and_group(
    built: mk.MarkushResult,
) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("Cn1ncc2cc([N+](=O)[O-])ccc12"))
    assert not ok
    assert len(reasons) == 1
    c5 = next(n for n, v in built.spec.variables.items() if any(c.type == "halo" for c in v.allowed))
    assert reasons[0].startswith(f"{c5}:")
    assert "nitro" in reasons[0]
    assert "[N+](=O)[O-]" in reasons[0] or "O=[N+]([O-])" in reasons[0]


def test_group_too_large_is_rejected_with_size_reason(built: mk.MarkushResult) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("CCCCn1ncc2cc(Cl)ccc12"))
    assert not ok
    n1 = next(n for n, v in built.spec.variables.items() if any(c.type == "arylalkyl" for c in v.allowed))
    assert reasons[0].startswith(f"{n1}:")
    assert "CCCC" in reasons[0] and "size" in reasons[0]


def test_aryl_on_n1_rejected_because_class_not_allowed_there(built: mk.MarkushResult) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("c1ccccc1-n1ncc2cc(Cl)ccc12"))
    assert not ok
    n1 = next(n for n, v in built.spec.variables.items() if any(c.type == "arylalkyl" for c in v.allowed))
    assert reasons[0].startswith(f"{n1}:") and "aryl" in reasons[0]


def test_substituted_ring_rejected_when_class_not_optionally_substituted(built: mk.MarkushResult) -> None:
    # series has plain phenyl / pyridyl at C3 only; a tolyl is a substituted aryl
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("Cn1nc(-c2ccc(C)cc2)c2cc(Cl)ccc12"))
    c3 = next(n for n, v in built.spec.variables.items() if any(c.type == "cyano" for c in v.allowed))
    assert not ok
    assert reasons[0].startswith(f"{c3}:") and "substituted" in reasons[0]


def test_extra_group_at_core_position_without_variable_is_rejected(built: mk.MarkushResult) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("Cn1ncc2cc(Cl)c(C)cc12"))  # 6-methyl
    assert not ok
    assert len(reasons) == 1
    assert "no variable" in reasons[0] and "C" in reasons[0]


def test_molecule_without_core_is_rejected(built: mk.MarkushResult) -> None:
    ok, reasons = mk.covers(built.spec, Chem.MolFromSmiles("Clc1ccc2occc2c1"))
    assert not ok
    assert "core" in reasons[0]


def test_covers_with_bad_spec_does_not_crash() -> None:
    spec = mk.MarkushSpec(core_smarts="[#6](", variables={})
    ok, reasons = mk.covers(spec, Chem.MolFromSmiles("CCO"))
    assert not ok and "SMARTS" in reasons[0]


def test_covers_hydrogen_not_allowed_when_variable_has_no_h() -> None:
    # every member carries a halogen on C5, so the C5 variable never saw hydrogen
    smis = ("Cn1ncc2cc(Cl)ccc12", "[nH]1nc(C)c2cc(F)ccc12", "CCn1nc(C)c2cc(Br)ccc12",
            "Cn1nc(CC)c2cc(Cl)ccc12", "[nH]1ncc2cc(Br)ccc12")
    res = mk.build_markush([Chem.MolFromSmiles(s) for s in smis], [f"m{i}" for i in range(5)])
    halo_var = next(n for n, v in res.spec.variables.items() if any(c.type == "halo" for c in v.allowed))
    assert all(c.type != "hydrogen" for c in res.spec.variables[halo_var].allowed)
    ok, reasons = mk.covers(res.spec, Chem.MolFromSmiles("Cn1ncc2ccccc12"))
    assert not ok
    assert reasons == [f"{halo_var}: hydrogen is not allowed"] or (
        len(reasons) == 1 and reasons[0].startswith(f"{halo_var}:") and "hydrogen" in reasons[0]
    )


def test_covers_rejects_class_via_smarts_refinement() -> None:
    cls = mk.SubstituentClass(type="alkyl", min_c=1, max_c=4, smarts="[#0]-[CH3]")
    spec = mk.MarkushSpec(
        core_smarts="[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1-[*:1]",
        variables={"R1": mk.Variable(name="R1", position=1, allowed=[cls, mk.SubstituentClass(type="hydrogen")])},
    )
    assert mk.covers(spec, Chem.MolFromSmiles("Cc1ccccc1"))[0]
    ok, reasons = mk.covers(spec, Chem.MolFromSmiles("CCc1ccccc1"))
    assert not ok and reasons[0].startswith("R1:")


def test_literal_class_matches_exact_group_only() -> None:
    lit = mk.classify_group("CC(=O)N[*:1]")
    spec = mk.MarkushSpec(
        core_smarts="[#6]1:[#6]:[#6]:[#6]:[#6]:[#6]:1-[*:1]",
        variables={"R1": mk.Variable(name="R1", position=1, allowed=[
            mk.SubstituentClass(type="literal", min_c=lit.min_c, max_c=lit.max_c, smarts=lit.smarts),
            mk.SubstituentClass(type="hydrogen")])},
    )
    assert mk.covers(spec, Chem.MolFromSmiles("CC(=O)Nc1ccccc1"))[0]
    assert not mk.covers(spec, Chem.MolFromSmiles("CCC(=O)Nc1ccccc1"))[0]


# ----------------------------------------------------------------------------- ring closures
CLOSURE_SERIES = ["c1ccc2c(c1)CCC2", "Cc1ccccc1C", "c1ccccc1", "CCc1ccccc1CC", "c1ccc2c(c1)CCCC2"]


def test_ring_closure_detected_and_covers_checks_it() -> None:
    mols = [Chem.MolFromSmiles(s) for s in CLOSURE_SERIES]
    res = mk.build_markush(mols, [f"c{i}" for i in range(len(mols))])
    assert res.decomposition.unmatched == []
    assert len(res.spec.closures) == 1
    clo = res.spec.closures[0]
    assert len(clo.variables) == 2
    assert clo.ring_sizes == [5, 6]
    # a new fused 5-ring is covered, a 7-ring is not
    assert mk.covers(res.spec, Chem.MolFromSmiles("c1ccc2c(c1)CCC2"))[0]
    ok, reasons = mk.covers(res.spec, Chem.MolFromSmiles("c1ccc2c(c1)CCCCC2"))
    assert not ok and "ring" in reasons[0]


# ----------------------------------------------------------------------------- validate_spec, converter
def test_validate_spec_flags_unchecked_kinds() -> None:
    spec = mk.MarkushSpec(
        core_smarts="[#6]",
        variables={"X1": mk.Variable(name="X1", kind="atom"), "n": mk.Variable(name="n", kind="index")},
    )
    issues = mk.validate_spec(spec)
    assert {i.code for i in issues} >= {"VARIABLE_KIND_NOT_CHECKED"}
    assert all(i.severity in ("info", "warning") for i in issues)


def test_validate_spec_flags_bad_smarts() -> None:
    issues = mk.validate_spec(mk.MarkushSpec(core_smarts="[#6](", variables={}))
    assert any(i.code == "CORE_SMARTS_INVALID" and i.severity == "error" for i in issues)


def test_to_models_spec(built: mk.MarkushResult) -> None:
    from patentgen import models

    ms = mk.to_models_spec(built.spec)
    assert isinstance(ms, models.MarkushSpec)
    assert ms.core_smarts == built.spec.core_smarts
    assert {v.name for v in ms.variables} == set(built.spec.variables)
    assert all(c.name for c in ms.classes)


# ----------------------------------------------------------------------------- example data of the project
def _example_mols() -> tuple[list[Chem.Mol], list[str]]:
    sup = Chem.SDMolSupplier(str(DATA / "ism_mols.sdf"))
    mols = [m for m in sup if m is not None]
    return mols, [f"ism{i + 1:02d}" for i in range(len(mols))]


def test_example_sdf_series_is_covered_by_its_own_spec() -> None:
    mols, ids = _example_mols()
    assert len(mols) == 15
    res = mk.build_markush(mols, ids)
    assert res.decomposition.unmatched == []
    assert not res.core.canceled and res.core.num_atoms >= 10
    for m, i in zip(mols, ids):
        ok, reasons = mk.covers(res.spec, m, ref=i)
        assert ok, (i, reasons)
    assert mk.validate_spec(res.spec) == []


def test_example_sdf_extra_group_rejected() -> None:
    mols, ids = _example_mols()
    res = mk.build_markush(mols, ids)
    # nitro on the pyrimidine core position that has no variable in the series
    probe = Chem.MolFromSmiles("COc1nc([N+](=O)[O-])nc(C2CC2)c1-c1cc2c(cn1)cnn2Cc1ccc(-n2nc(C(F)(F)F)cc2C)cc1")
    ok, reasons = mk.covers(res.spec, probe)
    assert not ok and reasons


def test_example_sdf_core_does_not_cut_rings() -> None:
    """The MCS of the heterogeneous example series is the pyrimidine fragment; the single ring atom
    that rdFMCS leaves behind must be trimmed so that no R-group has a dangling aromatic bond."""
    mols, ids = _example_mols()
    res = mk.build_markush(mols, ids)
    assert res.core.num_atoms == 11 and res.core.num_bonds == 12
    for row in res.decomposition.rows:
        for frag in row.groups.values():
            m = mk._smiles_keep_h(frag)
            assert m is not None, frag
            cls = row.classes["R1"]
            assert cls.type == "heteroaryl"


def test_trim_partial_rings_keeps_clean_core_unchanged() -> None:
    smarts = "[#6]1:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@1"
    assert mk._trim_partial_rings(smarts) == (smarts, 6, 6)


def test_trim_partial_rings_removes_lone_ring_atom() -> None:
    smarts = "[#6&R]-&!@[#6]1:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@[#6]:&@1"
    out, n_atoms, n_bonds = mk._trim_partial_rings(smarts)
    assert (n_atoms, n_bonds) == (6, 6)
    assert Chem.MolFromSmarts(out).GetNumAtoms() == 6


def test_no_stereo_warning_for_unassigned_cage_centres() -> None:
    cubane = Chem.MolFromSmiles("C12C3C4C1C5C2C3C45")
    _, issues = mk.standardize_mol(cubane)
    assert all(i.code != "STEREO_IGNORED" for i in issues)
