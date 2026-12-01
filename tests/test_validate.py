"""A5: one test per check of patentgen.validate on a deliberately broken copy of a clean draft."""
from __future__ import annotations

import pytest
from rdkit import Chem

from patentgen import validate as V
from patentgen.markush import core as mk
from patentgen.models import ActivityBin, AssayResult, Claim, Compound, PatentDraft, Source, SynthesisRecord
from patentgen.render import sections as sec

from test_markush_core import SERIES

SRC = Source(file="x.txt", location="1")
IDS = list(SERIES)[:5]


@pytest.fixture(scope="module")
def spec() -> mk.MarkushSpec:
    return mk.build_markush([Chem.MolFromSmiles(SERIES[i]) for i in IDS], IDS).spec


@pytest.fixture()
def draft(spec) -> PatentDraft:
    comps = [Compound(id=i, smiles=SERIES[i], patent_number=n) for n, i in enumerate(IDS, 1)]
    syn = [SynthesisRecord(compound_id=i, text=f"Prepared as described; yield 4{n}%.", source=SRC)
           for n, i in enumerate(IDS)]
    res = [AssayResult(compound_id=i, assay_id="usp1", value=20.0 + n, unit="nM", source=SRC) for n, i in enumerate(IDS)]
    bins = [ActivityBin(label="A", max=50, assay_id="usp1"), ActivityBin(label="B", min=50, assay_id="usp1")]
    ctx = sec.SectionContext(spec=spec, compounds=comps, syntheses=syn, bins=bins,
                             assays=[sec.AssayInfo("usp1", "USP1 IC50")],
                             activity={(i, "usp1"): sec.ActivityCell("A") for i in IDS})
    d = PatentDraft(compounds=comps, syntheses=syn, results=res, activity_bins=bins)
    sec.store_in_draft(d, sec.build_sections(ctx))
    return d


def codes(issues) -> set[str]:
    return {i.code for i in issues if i.severity != "info"}


def test_clean_draft_has_no_errors(draft, spec):
    assert not [i for i in V.run_all(draft, spec=spec) if i.severity == "error"]


def test_1_not_covered(draft, spec):
    extra = Compound(id="x", smiles="CCO", patent_number=6)
    assert "V1_NOT_COVERED" in codes(V.check_coverage(draft.model_copy(update={"compounds": [*draft.compounds, extra]}), spec))


def test_2_numbering_gap_duplicate_dangling(draft):
    comps = [c.model_copy(update={"patent_number": n}) for c, n in zip(draft.compounds, [1, 1, 3, 5, 6])]
    claims = [*draft.claims, Claim(number=len(draft.claims) + 1, text="Compound {{cmpd:ghost}}.")]
    got = codes(V.check_numbering(draft.model_copy(update={"compounds": comps, "claims": claims})))
    assert {"V2_DUPLICATE_NUMBER", "V2_NUMBERING_GAP", "V2_DANGLING_REF"} <= got


def test_3_example_without_data(draft):
    d = draft.model_copy(update={"syntheses": draft.syntheses[1:], "results": draft.results[1:]})
    assert codes(V.check_examples_data(d)) == {"V3_NO_SYNTHESIS", "V3_NO_ASSAY"}


def test_3_nd_counts_as_explicit_flag(draft):
    nd = AssayResult(compound_id=IDS[0], assay_id="usp1", value=None, raw="ND", source=SRC)
    d = draft.model_copy(update={"results": [nd, *draft.results[1:]]})
    assert not V.check_examples_data(d)


def test_4_claim_unknown_variable(draft, spec):
    claims = [*draft.claims, Claim(number=len(draft.claims) + 1, text="The compound of claim 1, wherein R99 is H.",
                                   depends_on=[1])]
    assert "CLAIM_UNKNOWN_VARIABLE" in codes(V.check_claim_refs(draft.model_copy(update={"claims": claims}), spec))


def test_5_definition_mismatch(draft, spec):
    dd = draft.sections["DETAILED DESCRIPTION"]
    first = sec.variable_definitions(spec)[0]
    broken = dd.replace(first, first + " or nitro")
    got = codes(V.check_definitions(draft.model_copy(update={"sections": {**draft.sections, "DETAILED DESCRIPTION": broken}}), spec))
    assert {"V5_DEFINITION_MISSING", "V5_DEFINITION_EXTRA"} <= got


def test_6_number_not_in_source(draft):
    s = {**draft.sections, "SUMMARY": draft.sections["SUMMARY"] + "\n\nCompound showed IC50 of 3.7 nM."}
    issues = V.check_numbers(draft.model_copy(update={"sections": s}), [])
    assert codes(issues) == {"V6_NUMBER_NOT_IN_SOURCE"} and "3.7" in issues[0].message


def test_7_leftover_placeholder(draft):
    s = {**draft.sections, "SUMMARY": draft.sections["SUMMARY"] + "\n\nThe target is {{target}} and {name}. TODO"}
    assert len(V.check_placeholders(draft.model_copy(update={"sections": s}))) == 3


def test_8_citation_not_in_inputs(draft):
    s = {**draft.sections, "SUMMARY": draft.sections["SUMMARY"] + "\n\nSee Smith et al. and WO 2023/083285."}
    d = draft.model_copy(update={"sections": s})
    assert len(V.check_citations(d, [])) == 2
    assert len(V.check_citations(d, ["Background cites WO2023083285 A1 (Smith et al., 2021)."])) == 0


def test_markdown_groups_by_severity(draft):
    md = V.to_markdown([V._issue("error", "E", "bad"), V._issue("warning", "W", "meh")])
    assert md.index("## error") < md.index("## warning") and "`E` bad" in md
