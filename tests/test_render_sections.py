"""Tests for patentgen.render.sections (task B3): English patent text from structured data.

Fixtures: the hand-built 15-compound indazole series of tests/test_markush_core.py and the example SDF
tests/data/ism_mols.sdf (test data only). Synthesis texts, protocols and activity values below are
placeholders written for the tests; they are not claims about real compounds. The LLM is never called
for real: a scripted FakeProvider is used.
"""
from __future__ import annotations

import re
from collections import Counter
from pathlib import Path
from types import SimpleNamespace

import pytest
from rdkit import Chem
from rdkit.Chem import Descriptors

from patentgen import llm
from patentgen.markush import core as mk
from patentgen.models import (
    ActivityBin,
    AssayProtocol,
    AssayResult,
    Compound,
    PatentDraft,
    Source,
    SynthesisRecord,
)
from patentgen.render import sections as sec

from test_markush_core import SERIES

DATA = Path(__file__).parent / "data"
PLACEHOLDER = re.compile(r"\{\{[a-z]+:[^{}]+\}\}")
CMPD = re.compile(r"\{\{cmpd:([^{}]+)\}\}")
SRC = Source(file="synthesis.txt", location="Compound 1")


# ------------------------------------------------------------------------------------ helpers
def oxford(items: list[str], conj: str = "and") -> str:
    if len(items) == 1:
        return items[0]
    if len(items) == 2:
        return f"{items[0]} {conj} {items[1]}"
    return ", ".join(items[:-1]) + f", {conj} {items[-1]}"


def calc_mh(smiles: str) -> float:
    return round(Descriptors.ExactMolWt(Chem.MolFromSmiles(smiles)) + 1.007276, 1)


def make_bins(assay_id: str) -> list[ActivityBin]:
    return [
        ActivityBin(label="A", max=50, assay_id=assay_id),
        ActivityBin(label="B", min=50, max=1000, assay_id=assay_id),
        ActivityBin(label="C", min=1000, max=10000, assay_id=assay_id),
        ActivityBin(label="D", min=10000, assay_id=assay_id),
    ]


LEGEND = "A: IC50 < 50 nM; B: 50 nM \u2264 IC50 < 1000 nM; C: 1000 nM \u2264 IC50 < 10000 nM; D: IC50 \u2265 10000 nM"


def cell(cat: str | None, n: int = 1) -> sec.ActivityCell:
    return sec.ActivityCell(category=cat, sources=[Source(file="activity.csv", location=f"row {n}")])


# ------------------------------------------------------------------------------------ fixtures
@pytest.fixture(scope="module")
def series_spec() -> mk.MarkushSpec:
    mols = [Chem.MolFromSmiles(s) for s in SERIES.values()]
    return mk.build_markush(mols, list(SERIES)).spec


@pytest.fixture()
def ctx(series_spec: mk.MarkushSpec) -> sec.SectionContext:
    compounds = [Compound(id=cid, smiles=smi) for cid, smi in SERIES.items()]
    s01, s02, s03 = SERIES["s01"], SERIES["s02"], SERIES["s03"]
    syntheses = [
        SynthesisRecord(compound_id=None, compound_ref="Intermediate A",
                        text="Intermediate A was obtained from the starting material by Suzuki coupling.",
                        yield_pct=46.0, analytics={"mh": [277.2], "block_kind": "intermediate"}, source=SRC),
        SynthesisRecord(compound_id="s01", compound_ref="1",
                        text="A mixture of the chloride and the boronate in dioxane was stirred at 100 C for 16 h.",
                        yield_pct=32.0, analytics={"mh": [calc_mh(s01)], "nmr": "1H NMR (400 MHz): 9.17 (s, 1H)"},
                        source=SRC),
        SynthesisRecord(compound_id="s02", compound_ref="2",
                        text="The title compound was prepared in the same manner.", yield_pct=39.0,
                        analytics={"mh": [calc_mh(s02)]}, source=Source(file="synthesis.txt", location="Compound 2")),
        SynthesisRecord(compound_id="s03", compound_ref="3",
                        text="The title compound was prepared by alkylation.", yield_pct=None,
                        analytics={}, source=Source(file="synthesis.txt", location="Compound 3")),
    ]
    protocols = [
        AssayProtocol(id="A1", name="USP1 enzymatic assay", text="Human USP1/UAF1 was incubated with the compound.",
                      source=Source(file="bio.txt", location="para 1")),
        AssayProtocol(id="A2", name="Cell proliferation assay", text="Cells were seeded in 384-well plates.",
                      source=Source(file="bio.txt", location="para 2")),
    ]
    assays = [
        sec.AssayInfo(id="usp1", label="USP1 IC50", protocol_id="A1"),
        sec.AssayInfo(id="cell", label="MDA-MB-436 IC50", protocol_id="A2"),
    ]
    activity = {
        ("s01", "usp1"): cell("A", 1), ("s01", "cell"): cell("B", 1),
        ("s02", "usp1"): cell("B", 2), ("s02", "cell"): cell("B", 2),
        ("s03", "usp1"): cell("C", 3), ("s03", "cell"): cell(None, 3),
    }
    return sec.SectionContext(
        spec=series_spec, compounds=compounds, syntheses=syntheses, protocols=protocols, assays=assays,
        bins=make_bins("usp1") + make_bins("cell"), activity=activity,
        use=sec.UseSpec(target="ubiquitin specific protease 1 (USP1)", disease="cancer"),
    )


def narrow_r3(ctx: sec.SectionContext) -> sec.Narrowing:
    return sec.Narrowing(restrictions={"R3": [mk.SubstituentClass(type="halo"),
                                              mk.SubstituentClass(type="alkyl", min_c=1, max_c=1)]})


def codes(issues) -> list[str]:
    return [i.code for i in issues]


def errors(issues) -> list:
    return [i for i in issues if i.severity == "error"]


def scripted(transform):
    """FakeProvider whose answer is transform(paragraph); the paragraph is whatever follows 'TEXT:\\n'."""
    seen: list[str] = []

    def responder(messages):
        text = messages[-1]["content"].split("TEXT:\n", 1)[1]
        seen.append(text)
        return transform(text)

    return llm.FakeProvider(responder), seen


def client_for(provider, tmp_path) -> llm.LLMClient:
    return llm.LLMClient(provider, "fake-model", tmp_path / "cache")


# ------------------------------------------------------------------------------------ small formatters
def test_join_list():
    assert sec.join_list(["a"]) == "a"
    assert sec.join_list(["a", "b"]) == "a and b"
    assert sec.join_list(["a", "b", "c"]) == "a, b, and c"
    assert sec.join_list(["a", "b", "c"], "or") == "a, b, or c"
    assert sec.join_list([]) == ""


def test_class_phrase_typed_classes():
    assert sec.class_phrase(mk.SubstituentClass(type="hydrogen")) == "hydrogen"
    assert sec.class_phrase(mk.SubstituentClass(type="halo")) == "halo"
    assert sec.class_phrase(mk.SubstituentClass(type="alkyl", min_c=1, max_c=6)) == "C1-6 alkyl"
    assert sec.class_phrase(mk.SubstituentClass(type="alkyl", min_c=1, max_c=6, optionally_substituted=True)) \
        == "optionally substituted C1-6 alkyl"
    assert sec.class_phrase(mk.SubstituentClass(type="aryl", min_c=6, max_c=6)) == "C6 aryl"


def test_class_phrase_literal_becomes_group_placeholder():
    phrase = sec.class_phrase(mk.SubstituentClass(type="literal", smarts="[*]C1CC1"))
    assert phrase.startswith("{{group:") and phrase.endswith("}}")
    assert "C1CC1" in phrase
    assert PLACEHOLDER.fullmatch(phrase)


def test_class_phrase_atom_variable_uses_element_symbol():
    assert sec.class_phrase(mk.SubstituentClass(type="literal", smarts="[#7]"), kind="atom") == "N"
    assert sec.class_phrase(mk.SubstituentClass(type="literal", smarts="[#6]"), kind="atom") == "C"


# ------------------------------------------------------------------------------------ variable definitions
def test_definitions_match_spec_exactly(series_spec):
    """Independent oracle: one line per variable built from the spec's own class labels."""
    lines = sec.variable_definitions(series_spec)
    expected = [f"each {name} is independently selected from {oxford([c.label for c in var.allowed])}"
                for name, var in series_spec.variables.items()]
    assert lines == expected


def test_definitions_group_variables_with_identical_classes():
    same = [mk.SubstituentClass(type="hydrogen"), mk.SubstituentClass(type="halo")]
    other = [mk.SubstituentClass(type="alkyl", min_c=1, max_c=3)]
    spec = mk.MarkushSpec(core_smarts="c1ccccc1[*:1][*:2][*:3]", variables={
        "R1": mk.Variable(name="R1", allowed=same, position=1),
        "R2": mk.Variable(name="R2", allowed=other, position=2),
        "R3": mk.Variable(name="R3", allowed=list(same), position=3),
    })
    assert sec.variable_definitions(spec) == [
        "each of R1 and R3 is independently selected from hydrogen and halo",
        "R2 is C1-3 alkyl",
    ]


def test_definitions_atom_variable_and_closure():
    spec = mk.MarkushSpec(core_smarts="c1ccccc1[*:1]", variables={
        "X1": mk.Variable(name="X1", kind="atom", position=1, allowed=[
            mk.SubstituentClass(type="literal", smarts="[#7]"), mk.SubstituentClass(type="literal", smarts="[#6]")]),
        "R1": mk.Variable(name="R1", position=2, allowed=[mk.SubstituentClass(type="alkyl", min_c=1, max_c=2)]),
        "R2": mk.Variable(name="R2", position=3, allowed=[mk.SubstituentClass(type="alkyl", min_c=1, max_c=2)]),
    }, closures=[mk.Closure(variables=["R1", "R2"], ring_sizes=[5, 6])])
    lines = sec.variable_definitions(spec)
    assert "X1 is N or C" in lines
    assert any(l == "R1 and R2 may be taken together with the atoms to which they are attached "
                    "to form a 5- or 6-membered ring" for l in lines)


def test_definitions_with_restrictions_replace_only_named_variables(series_spec, ctx):
    r = narrow_r3(ctx).restrictions
    lines = sec.variable_definitions(series_spec, r)
    base = sec.variable_definitions(series_spec)
    assert lines[:2] == base[:2]
    assert lines[2] == "each R3 is independently selected from halo and C1 alkyl"


# ------------------------------------------------------------------------------------ claims
def test_claim_1_patent_style(ctx):
    res = sec.claims(ctx)
    c1 = res.claims[0]
    assert c1.number == 1 and c1.depends_on == []
    assert c1.text.startswith("A compound of Formula (I), or a pharmaceutically acceptable salt thereof,")
    assert "{{formula:I}}" in c1.text
    assert "wherein:" in c1.text
    for line in sec.variable_definitions(ctx.spec):
        assert line in c1.text
    assert c1.text.endswith(".")


def test_claim_1_defines_every_spec_variable(ctx):
    c1 = sec.claims(ctx).claims[0].text
    for name in ctx.spec.variables:
        assert re.search(rf"\b{name}\b", c1), name


def test_claims_reference_existing_variables(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    res = sec.claims(ctx)
    var_token = re.compile(r"\b[A-Z][A-Za-z]?\d+\b")
    for claim in res.claims:
        text = PLACEHOLDER.sub(" ", claim.text)
        text = re.sub(r"Formula \([^)]*\)", " ", text)
        for tok in var_token.findall(text):
            if re.fullmatch(r"C\d+", tok):  # carbon counts of class labels
                continue
            assert tok in ctx.spec.variables, (claim.number, tok)
    assert not errors(sec.check_claims(res.claims, ctx.spec, {c.id for c in ctx.compounds}))


def test_dependent_claim_only_narrows(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    res = sec.claims(ctx)
    c2 = res.claims[1]
    assert c2.text == "The compound of claim 1, wherein R3 is halo or C1 alkyl."
    assert c2.depends_on == [1]


def test_dependent_claim_phrase_for_three_and_one_classes(ctx):
    ctx.narrowings = [
        sec.Narrowing(restrictions={"R1": [mk.SubstituentClass(type="hydrogen"),
                                           mk.SubstituentClass(type="alkyl", min_c=1, max_c=1),
                                           mk.SubstituentClass(type="alkyl", min_c=2, max_c=2)]}),
        sec.Narrowing(restrictions={"R2": [mk.SubstituentClass(type="hydrogen")]}),
    ]
    texts = [c.text for c in sec.claims(ctx).claims[1:3]]
    assert texts[0] == "The compound of claim 1, wherein R1 is selected from hydrogen, C1 alkyl, and C2 alkyl."
    assert texts[1] == "The compound of claim 1, wherein R2 is hydrogen."


def test_dependent_claim_can_depend_on_earlier_dependent_claim(ctx):
    ctx.narrowings = [
        narrow_r3(ctx),
        sec.Narrowing(restrictions={"R3": [mk.SubstituentClass(type="halo")]}, depends_on=2),
    ]
    res = sec.claims(ctx)
    assert res.claims[2].depends_on == [2]
    assert res.claims[2].text == "The compound of claim 2, wherein R3 is halo."


def test_narrowing_that_widens_is_rejected_with_issue(ctx):
    wide = sec.Narrowing(restrictions={"R3": [mk.SubstituentClass(type="aryl", min_c=6, max_c=10)]})
    ctx.narrowings = [wide]
    res = sec.claims(ctx)
    assert "NARROWING_NOT_WITHIN_PARENT" in codes(res.issues)
    assert not [c for c in res.claims if ", wherein R3" in c.text]


def test_narrowing_unknown_variable_is_rejected_with_issue(ctx):
    ctx.narrowings = [sec.Narrowing(restrictions={"R99": [mk.SubstituentClass(type="halo")]})]
    res = sec.claims(ctx)
    assert "NARROWING_UNKNOWN_VARIABLE" in codes(res.issues)
    assert all("R99" not in c.text for c in res.claims)
    assert not [c for c in res.claims if c.text.startswith("The compound of claim 1, wherein")]


def test_narrowing_of_atom_variable_matches_issue_example():
    atom = [mk.SubstituentClass(type="literal", smarts="[#7]"), mk.SubstituentClass(type="literal", smarts="[#6]")]
    spec = mk.MarkushSpec(core_smarts="c1ccccc1[*:1]", variables={"X1": mk.Variable(name="X1", kind="atom",
                                                                                   position=1, allowed=atom)})
    c = sec.SectionContext(spec=spec, compounds=[],
                           narrowings=[sec.Narrowing(restrictions={"X1": [atom[0]]})])
    res = sec.claims(c)
    assert res.claims[1].text == "The compound of claim 1, wherein X1 is N."


def test_narrowings_from_spec(series_spec):
    narrow = series_spec.model_copy(deep=True)
    narrow.variables["R3"].allowed = [c for c in narrow.variables["R3"].allowed if c.type in ("halo", "hydrogen")]
    result, issues = sec.narrowings_from_spec(series_spec, narrow)
    assert [list(n.restrictions) for n in result] == [["R3"]]
    assert [c.type for c in result[0].restrictions["R3"]] == [c.type for c in narrow.variables["R3"].allowed]
    assert not errors(issues)


def test_specific_compound_claims_use_placeholders(ctx):
    res = sec.claims(ctx)
    ids = [c.id for c in ctx.compounds]
    spec_claims = [c for c in res.claims if "selected from the group consisting of compound" in c.text]
    assert len(spec_claims) == 1
    sc = spec_claims[0]
    assert sc.text.startswith("The compound of claim 1, or a pharmaceutically acceptable salt thereof, selected from "
                              "the group consisting of compound {{cmpd:s01}}, compound {{cmpd:s02}}")
    assert CMPD.findall(sc.text) == ids
    assert sc.depends_on == [1]
    assert not re.search(r"compound \d", sc.text)  # no literal numbers


def test_uncovered_compound_goes_to_independent_claim_with_warning(ctx):
    ctx.compounds.append(Compound(id="odd", smiles="CCO"))
    res = sec.claims(ctx)
    assert "COMPOUND_NOT_COVERED" in codes(res.issues)
    indep = [c for c in res.claims if c.text.startswith("A compound, or a pharmaceutically acceptable salt thereof")]
    assert len(indep) == 1 and indep[0].depends_on == []
    assert CMPD.findall(indep[0].text) == ["odd"]
    dep = [c for c in res.claims if "selected from the group consisting of compound" in c.text
           and c.text.startswith("The compound of claim 1")]
    assert "odd" not in CMPD.findall(dep[0].text)


def test_compound_without_structure_is_not_assumed_covered(ctx):
    ctx.compounds.append(Compound(id="nostruct"))
    res = sec.claims(ctx)
    assert "COVERAGE_UNKNOWN" in codes(res.issues)
    assert "nostruct" in CMPD.findall(res.claims[-1].text) or any(
        "nostruct" in c.text for c in res.claims)


def test_coverage_check_can_be_disabled(ctx):
    ctx.compounds.append(Compound(id="odd", smiles="CCO"))
    ctx.check_coverage = False
    res = sec.claims(ctx)
    assert "COMPOUND_NOT_COVERED" not in codes(res.issues)


def test_composition_and_method_claims(ctx):
    res = sec.claims(ctx)
    texts = [c.text for c in res.claims]
    comp = next(c for c in res.claims if c.text.startswith("A pharmaceutical composition"))
    last_compound_claim = max(c.number for c in res.claims if "compound" in c.text.split(",")[0].lower()
                              and not c.text.startswith(("A pharmaceutical", "A method")))
    assert comp.text == (f"A pharmaceutical composition comprising the compound of any one of claims 1 to "
                         f"{last_compound_claim}, or a pharmaceutically acceptable salt thereof, and a "
                         f"pharmaceutically acceptable carrier or excipient.")
    assert comp.depends_on == list(range(1, last_compound_claim + 1))
    methods = [c for c in res.claims if c.text.startswith("A method")]
    assert len(methods) == 2
    assert methods[0].text.startswith("A method of inhibiting ubiquitin specific protease 1 (USP1) in a subject")
    assert methods[1].text.startswith("A method of treating cancer in a subject in need thereof")
    assert all(m.depends_on == list(range(1, last_compound_claim + 1)) for m in methods)
    assert texts[-1] == methods[-1].text


def test_method_claim_generic_when_use_unknown(ctx):
    ctx.use = sec.UseSpec()
    res = sec.claims(ctx)
    methods = [c for c in res.claims if c.text.startswith("A method")]
    assert len(methods) == 1
    assert methods[0].text.startswith("A method of treating a disease or disorder in a subject in need thereof")
    assert "USE_NOT_SPECIFIED" in codes(res.issues)


def test_claims_numbering_is_sequential_and_dependencies_point_back(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    res = sec.claims(ctx)
    assert [c.number for c in res.claims] == list(range(1, len(res.claims) + 1))
    for c in res.claims:
        assert all(d < c.number for d in c.depends_on)
    assert res.text.splitlines()[0].startswith("1. A compound of Formula (I)")


def test_claims_placeholders_all_refer_to_known_ids(ctx):
    res = sec.claims(ctx)
    known = {c.id for c in ctx.compounds}
    for c in res.claims:
        assert set(CMPD.findall(c.text)) <= known


def test_claims_never_contain_source_codes_or_numbers_of_compounds():
    """Source codes and patent numbers must not leak into claims: only {{cmpd:ID}} placeholders."""
    spec = mk.build_markush([Chem.MolFromSmiles(s) for s in SERIES.values()], list(SERIES)).spec
    comps = [Compound(id=cid, smiles=smi, source_codes=[f"ISM-{i}"], patent_number=i + 1)
             for i, (cid, smi) in enumerate(SERIES.items())]
    res = sec.claims(sec.SectionContext(spec=spec, compounds=comps))
    assert "ISM-" not in res.text
    assert not re.search(r"compound \d", res.text)


def test_check_claims_detects_problems(ctx):
    from patentgen.models import Claim
    bad = [
        Claim(number=1, text="A compound of Formula (I), wherein: each R1 is hydrogen."),
        Claim(number=2, text="The compound of claim 1, wherein R9 is halo.", depends_on=[1]),
        Claim.model_construct(number=3, text="The compound of claim 3, wherein R1 is hydrogen.", depends_on=[3]),
        Claim(number=4, text="The compound of claim 1, compound {{cmpd:zzz}}.", depends_on=[1]),
    ]
    found = codes(sec.check_claims(bad, ctx.spec, {c.id for c in ctx.compounds}))
    assert "CLAIM1_VARIABLE_MISSING" in found
    assert "CLAIM_UNKNOWN_VARIABLE" in found
    assert "CLAIM_BAD_DEPENDENCY" in found
    assert "CLAIM_UNKNOWN_COMPOUND" in found


def test_variable_without_classes_gives_error_issue_and_no_crash():
    spec = mk.MarkushSpec(core_smarts="c1ccccc1[*:1][*:2]", variables={
        "R1": mk.Variable(name="R1", position=1, allowed=[mk.SubstituentClass(type="halo")]),
        "R2": mk.Variable(name="R2", position=2, allowed=[]),
    })
    res = sec.claims(sec.SectionContext(spec=spec, compounds=[]))
    assert "VARIABLE_UNDEFINED" in codes(res.issues)
    assert errors(res.issues)
    assert "R1" in res.claims[0].text


# ------------------------------------------------------------------------------------ detailed description
def test_detailed_description_markush_text_equals_spec(ctx):
    """Parse the definitions back out of the text and compare with the spec's classes."""
    text = sec.detailed_description(ctx).text
    for name, var in ctx.spec.variables.items():
        m = re.search(rf"each {name} is independently selected from (.+?)[;.]\n", text + "\n")
        assert m, name
        body = m.group(1)
        parts = [p.strip() for p in re.split(r",\s*(?:and\s+)?|\s+and\s+", body) if p.strip()]
        assert parts == [c.label for c in var.allowed], name
    assert "{{formula:I}}" in text


def test_detailed_description_definitions_equal_claim_1_definitions(ctx):
    dd = sec.detailed_description(ctx).text
    c1 = sec.claims(ctx).claims[0].text
    for line in sec.variable_definitions(ctx.spec):
        assert line in dd and line in c1


def test_detailed_description_lists_narrowings_as_embodiments(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    text = sec.detailed_description(ctx).text
    assert "In some embodiments of Formula (I), R3 is halo or C1 alkyl." in text


def test_detailed_description_has_no_invented_numbers(ctx):
    text = PLACEHOLDER.sub(" ", sec.detailed_description(ctx).text)
    allowed = set(re.findall(r"\d+", " ".join(c.label for v in ctx.spec.variables.values() for c in v.allowed)))
    allowed |= {n for v in ctx.spec.variables for n in re.findall(r"\d+", v)}
    allowed |= {"1"}  # Table 1
    assert set(re.findall(r"\d+", text)) <= allowed


# ------------------------------------------------------------------------------------ summary
def test_summary_structure_and_placeholders(ctx):
    res = sec.summary(ctx)
    t = res.text
    assert t.startswith("In one aspect, provided herein is a compound of Formula (I)")
    assert "{{formula:I}}" in t
    assert "pharmaceutical composition" in t
    assert "A method of" not in t and "method of inhibiting ubiquitin specific protease 1 (USP1)" in t
    assert set(CMPD.findall(t)) <= {c.id for c in ctx.compounds}
    assert not re.search(r"compound \d", t)


def test_summary_activity_sentence_is_computed_from_data(ctx):
    t = sec.summary(ctx).text
    assert ("In the USP1 IC50 assay, compound {{cmpd:s01}} showed IC50 values of less than 50 nM (category A)."
            in t.replace("\n", " "))


def test_summary_is_deterministic(ctx):
    assert sec.summary(ctx).text == sec.summary(ctx).text


# ------------------------------------------------------------------------------------ legend / activity adapters
def test_format_legend_matches_documented_format():
    assert sec.format_legend(make_bins("usp1")) == LEGEND
    assert sec.format_legend([ActivityBin(label="A", assay_id="x")], measure="Ki") == "A: any Ki"


def test_activity_from_results_uses_categories_and_sources():
    src = Source(file="a.csv", location="r1")
    rs = [
        AssayResult(compound_id="s01", assay_id="usp1", value=18.7, category="A", source=src),
        AssayResult(compound_id="s01", assay_id="usp1", value=20.0, category="A", source=Source(file="a.csv", location="r2")),
        AssayResult(compound_ref="X", assay_id="usp1", value=1.0, category="A", source=src),
        AssayResult(compound_id="s02", assay_id="usp1", value=None, source=src),
    ]
    cells, issues = sec.activity_from_results(rs)
    assert cells[("s01", "usp1")].category == "A"
    assert [s.location for s in cells[("s01", "usp1")].sources] == ["r1", "r2"]
    assert cells[("s02", "usp1")].category is None
    assert ("X", "usp1") not in cells
    assert "RESULT_NOT_LINKED" in codes(issues)


def test_activity_from_results_conflicting_categories_warn():
    src = Source(file="a.csv", location="r1")
    rs = [AssayResult(compound_id="s01", assay_id="u", value=1, category="A", source=src),
          AssayResult(compound_id="s01", assay_id="u", value=900, category="B", source=src)]
    cells, issues = sec.activity_from_results(rs)
    assert cells[("s01", "u")].category is None
    assert "ACTIVITY_CONFLICT" in codes(issues)


def test_activity_from_binning_duck_typing():
    fake = SimpleNamespace(cells={
        ("s01", "usp1"): SimpleNamespace(category="A", status="classified"),
        ("s02", "usp1"): SimpleNamespace(category="unclassified", status="unclassified"),
        ("s03", "usp1"): SimpleNamespace(category=None, status="nd"),
    })
    cells, issues = sec.activity_from_binning(fake)
    assert cells[("s01", "usp1")].category == "A"
    assert cells[("s02", "usp1")].category is None and cells[("s03", "usp1")].category is None
    assert "ACTIVITY_UNCLASSIFIED" in codes(issues)


# ------------------------------------------------------------------------------------ examples
def test_examples_blocks_and_text(ctx):
    res = sec.examples(ctx)
    t = res.text
    assert "## Example {{cmpd:s01}}" in t
    assert "{{structure:s01}}" in t
    assert "A mixture of the chloride and the boronate in dioxane was stirred at 100 C for 16 h." in t
    assert "Yield: 32%." in t.replace("\n", " ")
    assert f"LC-MS: [M+H]+ = {calc_mh(SERIES['s01'])}" in t
    assert "1H NMR (400 MHz): 9.17 (s, 1H)" in t
    assert "Molecular formula: " in t
    # intermediates come first and carry no compound number
    assert t.index("Intermediate A") < t.index("## Example {{cmpd:s01}}")
    # assay protocols are reproduced verbatim
    assert "Human USP1/UAF1 was incubated with the compound." in t
    assert "Cells were seeded in 384-well plates." in t


def test_examples_molecular_formula_comes_from_rdkit(ctx):
    from rdkit.Chem import rdMolDescriptors
    blocks, _ = sec.build_example_blocks(ctx)
    b = next(b for b in blocks if b.compound_id == "s02")
    assert b.formula == rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(SERIES["s02"]))
    assert f"Molecular formula: {b.formula}." in sec.examples(ctx).text


def test_examples_activity_table_and_legend(ctx):
    t = sec.examples(ctx).text
    rows = [l for l in t.splitlines() if l.startswith("|")]
    assert rows[0] == "| Example No. | USP1 IC50 | MDA-MB-436 IC50 |"
    assert rows[1] == "| --- | --- | --- |"
    assert "| {{cmpd:s01}} | A | B |" in rows
    assert "| {{cmpd:s02}} | B | B |" in rows
    assert "| {{cmpd:s03}} | C |  |" in rows  # missing value stays empty, never invented
    assert LEGEND in t
    assert t.count(LEGEND) == 1  # identical bins for both assays -> one legend


def test_examples_missing_cell_gives_aggregated_warning(ctx):
    res = sec.examples(ctx)
    miss = [i for i in res.issues if i.code == "ACTIVITY_MISSING"]
    assert len(miss) == 1 and miss[0].severity == "warning"
    assert miss[0].refs == ["s03:cell"]


def test_examples_separate_legends_when_bins_differ(ctx):
    ctx.bins = make_bins("usp1") + [ActivityBin(label="A", max=100, assay_id="cell"),
                                    ActivityBin(label="B", min=100, assay_id="cell")]
    t = sec.examples(ctx).text
    assert f"USP1 IC50: {LEGEND}" in t
    assert "MDA-MB-436 IC50: A: IC50 < 100 nM; B: IC50 \u2265 100 nM" in t


def test_examples_no_bins_warning(ctx):
    ctx.bins = make_bins("usp1")
    res = sec.examples(ctx)
    assert "NO_BINS" in codes(res.issues)


def test_examples_compounds_without_activity_are_omitted_from_table(ctx):
    t = sec.examples(ctx).text
    assert not any(l.startswith("| {{cmpd:s04}}") for l in t.splitlines())


def test_examples_orders_by_patent_number_when_all_assigned(ctx):
    for i, c in enumerate(ctx.compounds):
        c.patent_number = 100 - i
    t = sec.examples(ctx).text
    assert t.index("## Example {{cmpd:s03}}") < t.index("## Example {{cmpd:s02}}") < t.index("## Example {{cmpd:s01}}")


def test_examples_name_in_heading_only_if_in_source(ctx):
    ctx.compounds[0].names = ["6-chloro-1H-indazole"]
    ctx.compounds[0].source_codes = ["6-chloro-1H-indazole"]  # a code that looks like a name -> not used
    ctx.compounds[1].names = ["1-methylindazole"]
    t = sec.examples(ctx).text
    assert "## Example {{cmpd:s02}}: 1-methylindazole" in t
    assert "## Example {{cmpd:s01}}: 6-chloro" not in t


def test_examples_cyrillic_procedure_warns_but_is_kept(ctx):
    ctx.syntheses[1].text = "Смесь перемешивали 16 ч."
    res = sec.examples(ctx)
    assert "PROCEDURE_NOT_ENGLISH" in codes(res.issues)
    assert "Смесь перемешивали 16 ч." in res.text


def test_examples_mh_mismatch_warns(ctx):
    ctx.syntheses[1].analytics["mh"] = [999.9]
    assert "MH_MISMATCH" in codes(sec.examples(ctx).issues)


def test_examples_mh_mismatch_names_compound_whose_mass_fits(ctx):
    other = next(c for c in ctx.compounds if c.id != ctx.syntheses[1].compound_id and c.smiles)
    ctx.syntheses[1].analytics["mh"] = [sec._calc_mh(other.smiles)]
    issue = next(i for i in sec.examples(ctx).issues if i.code == "MH_MISMATCH")
    assert other.id in issue.message and other.id in issue.refs


def test_examples_mh_ok_has_no_mismatch(ctx):
    assert "MH_MISMATCH" not in codes(sec.examples(ctx).issues)


def test_examples_synthesis_for_unknown_compound_warns_and_is_skipped(ctx):
    ctx.syntheses.append(SynthesisRecord(compound_id="ghost", text="Ghost procedure.", source=SRC))
    res = sec.examples(ctx)
    assert "SYNTHESIS_COMPOUND_UNKNOWN" in codes(res.issues)
    assert "Ghost procedure." not in res.text


def test_examples_compound_without_synthesis_warns(ctx):
    res = sec.examples(ctx)
    assert "NO_SYNTHESIS" in codes(res.issues)


def test_examples_analytics_unrenderable_value_is_reported(ctx):
    ctx.syntheses[1].analytics["weird"] = {"a": 1}
    assert "ANALYTICS_UNRENDERABLE" in codes(sec.examples(ctx).issues)


def test_examples_sources_are_traced(ctx):
    res = sec.examples(ctx)
    files = {(s.file, s.location) for s in res.sources}
    assert ("synthesis.txt", "Compound 1") in files
    assert ("bio.txt", "para 1") in files
    assert ("activity.csv", "row 1") in files


def test_examples_all_placeholders_known(ctx):
    t = sec.examples(ctx).text
    known = {c.id for c in ctx.compounds}
    assert set(CMPD.findall(t)) <= known
    for m in re.finditer(r"\{\{structure:([^{}]+)\}\}", t):
        assert m.group(1) in known


def test_examples_intermediates_can_be_disabled(ctx):
    ctx.include_intermediates = False
    assert "Intermediate A" not in sec.examples(ctx).text


# ------------------------------------------------------------------------------------ preservation check
def test_check_preserved_accepts_rewording():
    a = "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM."
    b = "In one aspect, the present disclosure provides a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM."
    assert sec.check_preserved(a, b) == []


@pytest.mark.parametrize("bad", [
    "In one aspect, provided herein is a compound {{cmpd:s02}} of Formula (I) with IC50 below 50 nM.",   # id changed
    "In one aspect, provided herein is a compound of Formula (I) with IC50 below 50 nM.",                # placeholder lost
    "In one aspect, provided herein is a compound {{cmpd:s01}} {{cmpd:s01}} of Formula (I) with IC50 below 50 nM.",
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 60 nM.",   # number
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM, 12 mg.",
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (II) with IC50 below 50 nM.",  # label
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with Ki below 50 nM.",     # acronym-free but token IC50 lost
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM [1].",
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM (Smith et al., 2020).",
    "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM against BRCA mutants.",
    "",
    "  ",
])
def test_check_preserved_rejects_changes(bad):
    a = "In one aspect, provided herein is a compound {{cmpd:s01}} of Formula (I) with IC50 below 50 nM."
    assert sec.check_preserved(a, bad)


def test_check_preserved_rejects_category_letter_change():
    a = "compound {{cmpd:s01}} showed values in category A."
    assert sec.check_preserved(a, "compound {{cmpd:s01}} showed values in category B.")


def test_check_preserved_rejects_wild_length_change():
    a = "Provided herein is a composition."
    assert sec.check_preserved(a, "Provided herein is a composition " + "that is very useful and " * 30)


def test_polish_system_prompt_forbids_adding_content():
    p = sec.POLISH_SYSTEM.lower()
    for word in ("facts", "structures", "numbers", "citations", "placeholders"):
        assert word in p


# ------------------------------------------------------------------------------------ LLM polishing
def test_polish_accepted_when_numbers_and_placeholders_survive(ctx, tmp_path):
    prov, seen = scripted(lambda t: t.replace("provided herein is", "the present disclosure provides"))
    res = sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    assert "In one aspect, the present disclosure provides a compound of Formula (I)" in res.text
    assert res.polished >= 1 and res.rejected == 0
    assert seen  # the LLM was actually used


def test_polish_identity_gives_same_text(ctx, tmp_path):
    plain = sec.summary(ctx).text
    prov, _ = scripted(lambda t: t)
    res = sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    assert res.text == plain


def test_polish_rejected_changed_number_falls_back_to_template(ctx, tmp_path):
    plain = sec.summary(ctx).text
    prov, _ = scripted(lambda t: t.replace("50 nM", "60 nM"))
    res = sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    assert res.text == plain
    assert res.rejected >= 1
    assert "POLISH_REJECTED" in codes(res.issues)


def test_polish_rejected_added_citation_falls_back(ctx, tmp_path):
    plain = sec.detailed_description(ctx).text
    prov, _ = scripted(lambda t: t + " See Smith et al. [1].")
    res = sec.detailed_description(ctx, polish=True, client=client_for(prov, tmp_path))
    assert res.text == plain
    assert "POLISH_REJECTED" in codes(res.issues)


def test_polish_rejected_dropped_placeholder_falls_back(ctx, tmp_path):
    plain = sec.summary(ctx).text
    prov, _ = scripted(lambda t: PLACEHOLDER.sub("compound X", t))
    res = sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    assert res.text == plain
    assert "{{cmpd:s01}}" in res.text


def test_polish_llm_error_falls_back_with_issue(ctx, tmp_path):
    def boom(_):
        raise llm.LLMError("network down")

    res = sec.summary(ctx, polish=True, client=client_for(llm.FakeProvider(boom), tmp_path))
    assert res.text == sec.summary(ctx).text
    assert "POLISH_FAILED" in codes(res.issues)


def test_polish_only_sends_connecting_prose(ctx, tmp_path):
    ctx.narrowings = [narrow_r3(ctx)]
    prov, seen = scripted(lambda t: t)
    sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    sec.detailed_description(ctx, polish=True, client=client_for(prov, tmp_path))
    sec.examples(ctx, polish=True, client=client_for(prov, tmp_path))
    assert seen
    for text in seen:
        assert "independently selected from" not in text  # definitions are never sent
        assert "wherein R3" not in text and "R3 is halo" not in text  # embodiments neither
        assert not text.startswith("A compound of Formula")  # claims neither
        assert "|" not in text  # tables neither
        assert "Human USP1/UAF1" not in text and "A mixture of the chloride" not in text  # procedures neither


def test_polish_off_by_default_never_calls_llm(ctx, tmp_path):
    prov, seen = scripted(lambda t: t)
    client_for(prov, tmp_path)
    sec.summary(ctx)
    sec.examples(ctx)
    assert seen == []


def test_claims_are_never_polished(ctx, tmp_path):
    prov, seen = scripted(lambda t: t.upper())
    bundle = sec.build_sections(ctx, polish=True, client=client_for(prov, tmp_path))
    assert bundle.claims.claims[0].text.startswith("A compound of Formula (I)")
    assert all("COMPOUND OF FORMULA" not in c.text for c in bundle.claims.claims)
    assert not any(t.startswith(("A compound", "The compound", "A pharmaceutical", "A method")) for t in seen)


def test_polish_numbers_and_placeholders_identical_after_polish(ctx, tmp_path):
    plain = sec.summary(ctx).text
    prov, _ = scripted(lambda t: t.replace("In another aspect, provided herein is", "Further provided is"))
    res = sec.summary(ctx, polish=True, client=client_for(prov, tmp_path))
    assert Counter(PLACEHOLDER.findall(res.text)) == Counter(PLACEHOLDER.findall(plain))
    strip = lambda s: Counter(re.findall(r"\d+(?:\.\d+)?", PLACEHOLDER.sub(" ", s)))
    assert strip(res.text) == strip(plain)


# ------------------------------------------------------------------------------------ bundle / draft
def test_build_sections_and_store_in_draft(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    bundle = sec.build_sections(ctx)
    draft = PatentDraft()
    sec.store_in_draft(draft, bundle)
    assert set(draft.sections) == {"SUMMARY", "DETAILED DESCRIPTION", "EXAMPLES", "TECHNICAL FIELD", "ABSTRACT"}
    assert draft.claims == bundle.claims.claims
    assert len(draft.issues) == len(bundle.issues)
    assert draft.sections["SUMMARY"] == bundle.summary.text


def test_store_in_draft_replaces_previous_section_issues(ctx):
    bundle = sec.build_sections(ctx)
    draft = PatentDraft()
    sec.store_in_draft(draft, bundle)
    n = len(draft.issues)
    sec.store_in_draft(draft, bundle)
    assert len(draft.issues) == n


def test_context_is_not_mutated(ctx):
    ctx.narrowings = [narrow_r3(ctx)]
    before = ctx.spec.model_dump_json(), [c.model_dump_json() for c in ctx.compounds]
    sec.build_sections(ctx)
    assert (ctx.spec.model_dump_json(), [c.model_dump_json() for c in ctx.compounds]) == before


# ------------------------------------------------------------------------------------ end-to-end on the example SDF
def test_end_to_end_on_example_sdf():
    sup = Chem.SDMolSupplier(str(DATA / "ism_mols.sdf"))
    mols = [m for m in sup if m is not None]
    ids = [f"m{i:02d}" for i in range(1, len(mols) + 1)]
    spec = mk.build_markush(mols, ids).spec
    compounds = [Compound(id=i, smiles=Chem.MolToSmiles(m)) for i, m in zip(ids, mols)]
    c = sec.SectionContext(spec=spec, compounds=compounds, use=sec.UseSpec(disease="cancer"))
    bundle = sec.build_sections(c)
    assert not errors(bundle.claims.issues)
    assert not errors(sec.check_claims(bundle.claims.claims, spec, set(ids)))
    assert "COMPOUND_NOT_COVERED" not in codes(bundle.claims.issues)
    assert bundle.claims.claims[0].text.startswith("A compound of Formula (I)")
    for name in spec.variables:
        assert re.search(rf"\b{name}\b", bundle.claims.claims[0].text)
    assert set(CMPD.findall(bundle.claims.text)) == set(ids)


# ------------------------------------------------------------------------------------ robustness
def test_all_emitted_issue_codes_are_registered(ctx):
    """store_in_draft replaces issues by code, so every code this module emits must be in ISSUE_CODES."""
    seen: list = []
    seen += sec.build_sections(ctx).issues
    ctx.compounds.append(Compound(id="odd", smiles="CCO"))
    ctx.compounds.append(Compound(id="nostruct"))
    ctx.compounds.append(Compound(id="badsmi", smiles="not a smiles"))
    ctx.use = sec.UseSpec()
    ctx.narrowings = [sec.Narrowing(restrictions={"R99": [mk.SubstituentClass(type="halo")]}),
                      sec.Narrowing(restrictions={}, depends_on=7),
                      sec.Narrowing(restrictions={"R1": []}, depends_on=2)]
    ctx.syntheses[1].text = "Смесь."
    ctx.syntheses[1].analytics.update(mh=[999.9], weird={"a": 1})
    ctx.syntheses.append(SynthesisRecord(compound_id="ghost", text="x", source=SRC))
    ctx.activity[("ghost", "usp1")] = cell("A")
    ctx.bins = make_bins("usp1")
    ctx.assays[1].protocol_id = "nope"
    seen += sec.build_sections(ctx).issues
    assert seen
    assert {i.code for i in seen} <= sec.ISSUE_CODES
    assert {"COMPOUND_BAD_SMILES", "NARROWING_PARENT_REJECTED", "ASSAY_PROTOCOL_MISSING"} <= {i.code for i in seen}


def test_empty_data_does_not_crash(series_spec):
    c = sec.SectionContext(spec=series_spec, compounds=[])
    bundle = sec.build_sections(c)
    assert bundle.claims.claims[0].number == 1
    assert "Table" not in bundle.detailed_description.text
    assert bundle.examples.text.startswith("The following examples")
    assert not errors(bundle.issues)


def test_examples_without_activity_have_no_table(ctx):
    ctx.activity = {}
    t = sec.examples(ctx).text
    assert "Table 1" not in t and not any(l.startswith("|") for l in t.splitlines())


def test_activity_cells_for_assays_not_in_assay_list_are_derived(ctx):
    ctx.assays = []
    t = sec.examples(ctx).text
    assert "| Example No. | usp1 | cell |" in t.splitlines()
