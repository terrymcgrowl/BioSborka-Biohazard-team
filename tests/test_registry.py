"""A3: compound registry - matching cascade, duplicates/salts/stereoisomers, numbering, placeholders."""
import pytest
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey

from patentgen.models import AssayResult, Compound, Source, SynthesisRecord
from patentgen.registry import (accept_candidates, RefOcc, Registry, RegistryConfig, assign_numbers, build_registry, norm_code,
                                render_placeholders, resolve_manually)

SRC = Source(file="x", location="l")
PARA = "CC(=O)Nc1ccc(O)cc1"
BENZO = "CCOC(=O)c1ccc(N)cc1"
PYRR = "CCOC(=O)c1cccn1C"


def comp(i, smi, codes=(), names=()):
    m = Chem.MolFromSmiles(smi)
    return Compound(id=i, smiles=Chem.MolToSmiles(m), inchikey=MolToInchiKey(m), source_codes=list(codes), names=list(names))


class DictConv:
    def __init__(self, d): self.d = d
    def to_smiles(self, name): return self.d.get(name)


def occ(ref, file="t.csv", kind="result", name=None, mh=None, loc="B2"):
    return RefOcc(file=file, ref=ref, location=loc, kind=kind, product_name=name, mh=mh)


def link_of(reg, ref, file="t.csv"):
    return next(l for l in reg.links if l.compound_ref == ref and l.source.file == file)


# ----------------------------------------------------------------- code normalisation
@pytest.mark.parametrize("a,b", [("CPD-007", "cpd 7"), ("Example 7", "ex.7"), ("Cmpd. 007", "7"), ("Cpd.7", "Compound 7"),
                                 ("Соединение 12", "12"), ("№ 5", "5"), ("Example 12", "EXAMPLE-0012")])
def test_norm_code_equivalent(a, b):
    assert norm_code(a) == norm_code(b)


@pytest.mark.parametrize("a,b", [("ISM-007", "7"), ("A-12", "12"), ("CPD-10", "CPD-1"), ("12a", "12"), ("7", "70")])
def test_norm_code_different(a, b):
    assert norm_code(a) != norm_code(b)


# ----------------------------------------------------------------- stage 1: codes
def test_exact_and_normalised_code_match():
    reg = build_registry([comp("c1", PARA, ["CPD-001"]), comp("c2", BENZO, ["CPD-002"])],
                         [occ("CPD-001"), occ("cpd 2", loc="B3")])
    a, b = link_of(reg, "CPD-001"), link_of(reg, "cpd 2")
    assert (a.compound_id, a.method, a.confidence, a.status) == ("c1", "code", 1.0, "linked")
    assert (b.compound_id, b.method, b.status) == ("c2", "code", "linked") and 0.9 <= b.confidence < 1.0
    assert reg.review_queue == []


def test_ambiguous_code_goes_to_review():
    reg = build_registry([comp("c1", PARA, ["CPD-1"]), comp("c2", BENZO, ["Example 1"])], [occ("1")])
    (item,) = reg.review_queue
    assert item.reason == "ambiguous_code" and {c.compound_id for c in item.candidates} == {"c1", "c2"}
    assert link_of(reg, "1").status == "review" and link_of(reg, "1").compound_id is None


# ----------------------------------------------------------------- stage 2: names / structures
def test_name_reference_links_through_structure_not_through_the_sdf_name():
    conv = DictConv({"N-(4-hydroxyphenyl)acetamide": PARA})
    reg = build_registry([comp("c1", PARA)], [occ("N-(4-hydroxyphenyl)acetamide")], converter=conv)
    l = link_of(reg, "N-(4-hydroxyphenyl)acetamide")
    assert (l.compound_id, l.method, l.confidence) == ("c1", "structure", 1.0)


def test_salt_and_unknown_structure_are_reviewed_not_linked():
    conv = DictConv({"paracetamol": PARA, "benzocaine": BENZO})
    reg = build_registry([comp("c1", PARA + ".Cl")], [occ("paracetamol"), occ("benzocaine", loc="B3")], converter=conv)
    reasons = {i.compound_ref: i.reason for i in reg.review_queue}
    assert reasons == {"paracetamol": "form_mismatch", "benzocaine": "structure_not_in_sdf"}
    assert reg.review_queue[0].candidates[0].compound_id == "c1"


def test_synthesis_product_name_links_a_code_and_teaches_an_alias():
    conv = DictConv({"N-(4-hydroxyphenyl)acetamide": PARA})
    c = comp("c1", PARA)  # anonymous SDF record: no codes at all
    reg = build_registry(
        [c, comp("c2", BENZO)],
        [occ("CPD-007", file="notes.txt", kind="synthesis", name="N-(4-hydroxyphenyl)acetamide", loc="lines 1-9"),
         occ("Example 7", file="a.xlsx"), occ("cmpd 7", file="b.csv")],
        converter=conv)
    assert link_of(reg, "CPD-007", "notes.txt").method == "structure"
    for f, ref in (("a.xlsx", "Example 7"), ("b.csv", "cmpd 7")):
        l = link_of(reg, ref, f)
        assert (l.compound_id, l.method, l.confidence) == ("c1", "code", 0.9)
    assert sorted(reg.by_id("c1").source_codes) == ["CPD-007", "Example 7", "cmpd 7"]
    assert reg.by_id("c2").source_codes == []


def test_conflicting_evidence_is_an_error_not_a_silent_choice():
    conv = DictConv({"paracetamol": PARA, "benzocaine": BENZO})
    reg = build_registry([comp("c1", PARA), comp("c2", BENZO)],
                         [occ("7", file="a", kind="synthesis", name="paracetamol"),
                          occ("Example 7", file="b", kind="synthesis", name="benzocaine")], converter=conv)
    assert any(i.code == "code_conflict" and i.severity == "error" for i in reg.issues)


def test_intermediates_are_not_compounds():
    r = RefOcc(file="n", ref="Intermediate A", location="l", kind="synthesis", product_name=None, mh=None,
               intermediate=True)
    reg = build_registry([comp("c1", PARA)], [r])
    assert reg.links == [] and reg.review_queue == []


# ----------------------------------------------------------------- stage 3: fuzzy
def test_typo_in_a_name_links_by_fuzzy_match():
    c = comp("c1", PARA, names=["N-(4-hydroxyphenyl)acetamide"])
    reg = build_registry([c, comp("c2", BENZO, names=["ethyl 4-aminobenzoate"])], [occ("N-(4-hydroxyphenl)acetamide")])
    l = link_of(reg, "N-(4-hydroxyphenl)acetamide")
    assert (l.compound_id, l.method, l.status) == ("c1", "fuzzy", "linked") and 0.92 <= l.confidence < 1


def test_ambiguous_or_digit_different_fuzzy_match_goes_to_review():
    cs = [comp("c1", PARA, names=["ethyl 1-methyl-1H-pyrrole-2-carboxylate"]),
          comp("c2", PYRR, names=["ethyl 1-methyl-1H-pyrrole-3-carboxylate"])]
    reg = build_registry(cs, [occ("ethyl 1-methyl-1H-pyrrole-X-carboxylate")])
    assert [i.reason for i in reg.review_queue] == ["ambiguous_fuzzy"]
    assert {c.compound_id for c in reg.review_queue[0].candidates} == {"c1", "c2"}
    reg = build_registry(cs, [occ("ethyl 1-methyl-1H-pyrrole-4-carboxylate")])  # differs only in a digit
    assert [i.reason for i in reg.review_queue] == ["ambiguous_fuzzy"] or reg.review_queue[0].reason == "no_match"
    assert reg.links[0].status == "review"


def test_unmatched_reference_is_queued_with_mass_candidates():
    reg = build_registry([comp("c1", PARA), comp("c2", BENZO)],
                         [occ("CPD-99", file="n", kind="synthesis", mh=152.1, loc="lines 3-9")])
    (item,) = reg.review_queue
    assert item.reason == "no_match" and item.file == "n" and item.location == "lines 3-9"
    assert [(c.compound_id, c.why) for c in item.candidates] == [("c1", "mass")]  # paracetamol [M+H]+ = 152.07
    assert link_of(reg, "CPD-99", "n").status == "review"


# ----------------------------------------------------------------- duplicates / salts / stereoisomers
def test_identical_structures_are_merged_but_flagged():
    reg = build_registry([comp("c1", PARA, ["A-1"]), comp("c2", "Oc1ccc(NC(C)=O)cc1", ["B-7"], ["paracetamol"])], [])
    assert [c.id for c in reg.compounds] == ["c1"]
    c = reg.compounds[0]
    assert sorted(c.source_codes) == ["A-1", "B-7"] and c.names == ["paracetamol"] and reg.merged == {"c2": "c1"}
    assert [i.code for i in reg.issues] == ["duplicate_structure"] and reg.issues[0].severity == "warning"


def test_salts_and_stereoisomers_are_flagged_not_merged():
    reg = build_registry([comp("c1", PARA), comp("c2", PARA + ".Cl"),
                          comp("c3", "C[C@H](N)C(=O)O"), comp("c4", "C[C@@H](N)C(=O)O")], [])
    assert [c.id for c in reg.compounds] == ["c1", "c2", "c3", "c4"]
    assert sorted(i.code for i in reg.issues) == ["salt_form", "stereo_variants"]


# ----------------------------------------------------------------- manual resolution + attach
def test_manual_resolution_turns_a_review_item_into_a_link():
    reg = build_registry([comp("c1", PARA)], [occ("X-99", file="f")])
    assert len(reg.review_queue) == 1
    resolve_manually(reg, "X-99", "c1", file="f")
    assert reg.review_queue == []
    l = link_of(reg, "X-99", "f")
    assert (l.method, l.confidence, l.status, l.compound_id) == ("manual", 1.0, "linked", "c1")
    assert reg.by_id("c1").source_codes == ["X-99"]
    with pytest.raises(KeyError):
        resolve_manually(reg, "X-99", "nope", file="f")


def test_attach_sets_compound_id_on_records():
    reg = build_registry([comp("c1", PARA, ["CPD-1"])], [occ("CPD-1", file="s", kind="synthesis")])
    syn = [SynthesisRecord(compound_ref="CPD-1", text="t", source=Source(file="s", location="l"))]
    res = [AssayResult(compound_ref="CPD-1", assay_id="a", value=1, source=Source(file="t.csv", location="B2"))]
    syn2, res2 = reg.attach(syn, res)
    assert syn2[0].compound_id == "c1" and syn2[0].compound_ref == "CPD-1"
    assert res2[0].compound_id is None  # that (file, ref) pair was never linked: nothing is guessed


# ----------------------------------------------------------------- numbering
def _numbered_registry():
    cs = [comp("c1", PARA, ["A-1"]), comp("c2", BENZO, ["A-2"]), comp("c3", PYRR, ["A-3"]),
          comp("c4", "c1ccccc1CC(=O)O", ["A-4"])]
    refs = [occ("A-3", file="n", kind="synthesis", loc="lines 1-5"), occ("A-1", file="n", kind="synthesis", loc="lines 6-9"),
            occ("A-4", file="n", kind="synthesis", loc="lines 10-12")]
    return build_registry(cs, refs)


def test_numbers_are_gapless_deterministic_and_written_to_compounds():
    reg = _numbered_registry()
    nums = assign_numbers(reg, order="source")
    assert nums == {"c1": 1, "c2": 2, "c3": 3, "c4": 4}
    assert [c.patent_number for c in reg.compounds] == [1, 2, 3, 4]
    assert assign_numbers(reg, order="source") == nums


def test_numbering_orders():
    reg = _numbered_registry()
    assert assign_numbers(reg, order="synthesis") == {"c3": 1, "c1": 2, "c4": 3, "c2": 4}  # unseen compounds last
    assert assign_numbers(reg, order="activity", activity_keys={"c4": 5.0, "c2": 1.0, "c1": 9.0}) == {
        "c2": 1, "c4": 2, "c1": 3, "c3": 4}  # most potent first, no data last
    nums = assign_numbers(reg, order="series")
    assert sorted(nums.values()) == [1, 2, 3, 4]
    nums = assign_numbers(reg, order="source", only=lambda c: c.id in {"c2", "c4"})
    assert nums == {"c2": 1, "c4": 2} and reg.by_id("c1").patent_number is None
    with pytest.raises(ValueError):
        assign_numbers(reg, order="alphabetical")


def test_code_to_number_covers_every_known_code():
    conv = DictConv({"paracetamol": PARA})
    reg = build_registry([comp("c1", PARA, ["ISM-1"])],
                         [occ("Example 1", file="a", kind="synthesis", name="paracetamol")], converter=conv)
    assign_numbers(reg)
    assert reg.code_to_number() == {"ISM-1": 1, "Example 1": 1}


# ----------------------------------------------------------------- placeholders
def test_render_placeholders_substitutes_and_reports():
    out = render_placeholders("Compound {{cmpd:c1}} and {{ cmpd:sdf:m:3 }} but {{cmpd:zzz}}.", {"c1": 7, "sdf:m:3": 12})
    assert out.text == "Compound 7 and 12 but {{cmpd:zzz}}."
    assert out.unresolved == ["zzz"] and out.leftover == []


def test_render_detects_stale_source_codes():
    c2n = {"CPD-007": 1, "Example 12": 12, "cmpd 3": 3, "12": 12}
    out = render_placeholders("See CPD-007 and Example 12; cmpd 5 is unrelated; 12 mg.", {}, code_to_number=c2n)
    # 'Example 12' coincides with the new number 12 (legit label), '12' is digits-only (undetectable), cmpd 3 absent
    assert out.leftover == [("CPD-007", 1)]
    assert render_placeholders("clean text", {}, code_to_number=c2n).leftover == []


def test_render_detects_lower_case_leftover_and_counts():
    out = render_placeholders("cpd-007, CPD-007.", {}, code_to_number={"CPD-007": 2})
    assert out.leftover == [("CPD-007", 2)]


# ----------------------------------------------------------------- suggestions by numeric core
def test_other_prefix_family_is_only_suggested_then_confirmed_in_one_step():
    cs = [comp("c1", PARA, ["Cpd.7"]), comp("c2", BENZO, ["Cpd.8"])]
    reg = build_registry(cs, [occ("ISM-007", file="a.csv"), occ("ISM-008", file="a.csv", loc="B3")])
    assert [(i.reason, [(c.compound_id, c.why) for c in i.candidates]) for i in reg.review_queue] == [
        ("no_match", [("c1", "number")]), ("no_match", [("c2", "number")])]  # nothing linked automatically
    assert all(l.status == "review" for l in reg.links)
    assert accept_candidates(reg) == 2 and reg.review_queue == []
    assert link_of(reg, "ISM-007", "a.csv").method == "manual"
    assert reg.by_id("c1").source_codes == ["Cpd.7", "ISM-007"]


def test_suggestion_with_two_equal_cores_is_not_accepted():
    cs = [comp("c1", PARA, ["Cpd.7"]), comp("c2", BENZO, ["A-7"])]
    reg = build_registry(cs, [occ("ISM-007")])
    assert len(reg.review_queue[0].candidates) == 2
    assert accept_candidates(reg) == 0 and len(reg.review_queue) == 1
