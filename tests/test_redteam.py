"""Tests for patentgen.validate.redteam (task K5): one test per detector on a deliberately flawed draft,
plus rephrasing (fake LLM), markdown and DOCX output.

Fixture: the hand-built indazole series of tests/test_markush_core.py and the hand-made activity table of
tests/test_scope_sar.py (test data only).
"""
from __future__ import annotations

from pathlib import Path

import pytest
from docx import Document
from rdkit import Chem

from patentgen import llm
from patentgen.markush import core as mk
from patentgen.markush import variants as vr
from patentgen.models import AssayResult, Claim, Compound, Source
from patentgen.render import sections as sec
from patentgen.scope import sar
from patentgen.validate import redteam as rt

from test_markush_core import SERIES
from test_scope_sar import ACTIVITY, ORDER


@pytest.fixture(scope="module")
def table() -> vr.RGroupTable:
    res = mk.build_markush([Chem.MolFromSmiles(s) for s in SERIES.values()], list(SERIES))
    return vr.table_from_decomposition(res.decomposition)


@pytest.fixture(scope="module")
def vset(table) -> vr.VariantSet:
    return vr.build_variants(table)


def _claims(spec: mk.MarkushSpec, narrowings=()) -> list[Claim]:
    comps = [Compound(id=k, smiles=v) for k, v in SERIES.items()]
    return sec.claims(sec.SectionContext(spec=spec, compounds=comps, narrowings=list(narrowings),
                                         use=sec.UseSpec(target="USP1"))).claims


def _results(ids) -> list[AssayResult]:
    return [AssayResult(compound_id=i, assay_id="usp1", value=10.0, unit="nM", source=Source(file="t.csv")) for i in ids]


def _inp(spec, table, **kw) -> rt.RedTeamInput:
    return rt.RedTeamInput(claims=kw.pop("claims", None) or _claims(spec), spec=spec, table=table, **kw)


# ------------------------------------------------------------------------------------ 1 unsupported class
def test_detector1_class_without_examples(table, vset) -> None:
    spec = vset.specs["medium"].model_copy(deep=True)
    spec.variables["R3"].allowed.append(mk.SubstituentClass(type="alkynyl", min_c=2, max_c=6))
    found = rt.detect_unsupported_classes(_inp(spec, table))
    assert len(found) == 1
    f = found[0]
    assert f.severity == "high" and f.location == "claim 1, R3"
    assert "0 of 15 examples" in f.evidence and "C2-6 alkynyl" in f.objection
    assert rt.detect_unsupported_classes(_inp(vset.specs["medium"], table)) == []


# ------------------------------------------------------------------------------------ 2 undefined term
def test_detector2_vague_term_without_definition(table, vset) -> None:
    spec = vset.specs["broad"]
    found = {f.refs[0]: f for f in rt.detect_undefined_terms(_inp(spec, table))}
    assert "optionally substituted" in found
    assert "substituted" not in found  # only inside 'optionally substituted'
    assert found["optionally substituted"].location == "claim 1"
    assert found["optionally substituted"].numbers["n_occurrences"] >= 3


def test_detector2_definition_in_glossary_or_text_silences(table, vset) -> None:
    spec = vset.specs["broad"]
    g = rt.detect_undefined_terms(_inp(spec, table, glossary={"Optionally substituted": "with 1-3 halo"}))
    assert "optionally substituted" not in {f.refs[0] for f in g}
    t = rt.detect_undefined_terms(_inp(spec, table, sections={
        "DETAILED DESCRIPTION": 'The term "optionally substituted" means unsubstituted or substituted with halo.'}))
    assert "optionally substituted" not in {f.refs[0] for f in t}


# ------------------------------------------------------------------------------------ 3 narrow size support
def test_detector3_size_range_supported_by_sub_range(table, vset) -> None:
    found = rt.detect_narrow_size_support(_inp(vset.specs["broad"], table))
    r3 = [f for f in found if f.location == "claim 1, R3" and "alkoxy" in f.objection]
    assert len(r3) == 1
    assert r3[0].numbers["claimed_min"] == 1 and r3[0].numbers["claimed_max"] == 6
    assert r3[0].numbers["observed_max"] == 1 and "C1 groups" in r3[0].objection
    # R1 C1-6 alkyl: examples C1-C3 = 50 % of the range -> not reported
    assert not any(f.location == "claim 1, R1" and "C1-6 alkyl" in f.objection for f in found)
    assert rt.detect_narrow_size_support(_inp(vset.specs["narrow"], table)) == []


# ------------------------------------------------------------------------------------ 4 broader than variant
def test_detector4_claim_broader_than_selected_variant(table, vset) -> None:
    found = rt.detect_broader_than_variant(_inp(vset.specs["broad"], table, selected=vset.specs["medium"]))
    assert {f.location for f in found} == {"claim 1, R1", "claim 1, R2", "claim 1, R3"}
    assert all(f.severity == "high" for f in found)
    assert rt.detect_broader_than_variant(_inp(vset.specs["medium"], table, selected=vset.specs["broad"])) == []


def test_detector4_missing_variable(table, vset) -> None:
    sel = vset.specs["broad"].model_copy(deep=True)
    del sel.variables["R2"]
    found = rt.detect_broader_than_variant(_inp(vset.specs["medium"], table, selected=sel))
    assert [f.location for f in found] == ["claim 1, R2"]


# ------------------------------------------------------------------------------------ 5 not narrowing
def test_detector5_text_claim_repeating_parent(table, vset) -> None:
    spec = vset.specs["broad"]
    base = _claims(spec)
    defn = sec.join_list([sec.class_phrase(c) for c in spec.variables["R3"].allowed])
    bad = Claim(number=2, depends_on=[1], text=f"The compound of claim 1, wherein R3 is selected from {defn}.")
    good = Claim(number=3, depends_on=[1], text="The compound of claim 1, wherein R3 is halo.")
    claims = [base[0], bad, good]
    found = rt.detect_not_narrowing(_inp(spec, table, claims=claims))
    assert [f.location for f in found] == ["claim 2"]


def test_detector5_structured_widening_and_duplicate(table, vset) -> None:
    spec = vset.specs["medium"]
    c1 = _claims(spec)[0]
    wide = [mk.SubstituentClass(type="alkyl", min_c=1, max_c=6, optionally_substituted=True)]
    claims = [c1,
              Claim(number=2, depends_on=[1], text="The compound of claim 1, wherein R3 is optionally substituted C1-6 alkyl."),
              Claim(number=3, depends_on=[1], text="The compound of claim 1, wherein R3 is halo."),
              Claim(number=4, depends_on=[1], text="The compound of claim 1, wherein R3 is halo.")]
    found = rt.detect_not_narrowing(_inp(spec, table, claims=claims, restrictions={
        2: {"R3": wide}, 3: {"R3": [c for c in spec.variables["R3"].allowed if c.type == "halo"]}}))
    by_loc = {f.location: f for f in found}
    assert by_loc["claim 2"].severity == "high" and "not within claim 1" in by_loc["claim 2"].evidence
    assert "repeats claim 3" in by_loc["claim 4"].objection
    assert "claim 3" not in by_loc


def test_detector5_ladder_claims_are_clean(table, vset) -> None:
    res = sar.build_sar(table, vset, ACTIVITY, ORDER)
    spec = vset.specs["broad"]
    claims = _claims(spec, res.ladder.to_narrowings())
    found = rt.detect_not_narrowing(_inp(spec, table, claims=claims, restrictions=rt.restrictions_from_ladder(res.ladder)))
    assert found == []


# ------------------------------------------------------------------------------------ 6 inactive in scope
def test_detector6_inactive_examples_from_k4(table, vset) -> None:
    res = sar.build_sar(table, vset, ACTIVITY, ORDER)
    found = rt.detect_inactive_in_scope(_inp(vset.specs["broad"], table, inactive=res.inactive_in_scope))
    assert {f.refs[0] for f in found} == {"s01", "s06", "s09", "s14"}
    s14 = next(f for f in found if f.refs[0] == "s14")
    assert "R2 = {{group:" in s14.evidence and "category C" in s14.evidence
    assert s14.numbers == {"n_with_group": 1, "n_worst_with_group": 1}


# ------------------------------------------------------------------------------------ 7 example without assay
def test_detector7_examples_without_assay_data(table, vset) -> None:
    ids = list(SERIES)
    res = _results(ids[:-2]) + [AssayResult(compound_id=ids[-2], assay_id="usp1", value=None, raw="ND",
                                            source=Source(file="t.csv"))]
    found = rt.detect_examples_without_assay(_inp(vset.specs["medium"], table, results=res))
    assert [f.refs[0] for f in found] == ids[-2:]
    assert found[0].numbers == {"n_missing": 2, "n_examples": 15}
    assert rt.detect_examples_without_assay(_inp(vset.specs["medium"], table, results=_results(ids))) == []


# ------------------------------------------------------------------------------------ whole report
@pytest.fixture(scope="module")
def report(table, vset) -> rt.RedTeamReport:
    res = sar.build_sar(table, vset, ACTIVITY, ORDER)
    inp = rt.RedTeamInput(claims=_claims(vset.specs["broad"], res.ladder.to_narrowings()), spec=vset.specs["broad"],
                          table=table, selected=vset.specs["medium"], inactive=res.inactive_in_scope,
                          restrictions=rt.restrictions_from_ladder(res.ladder), results=_results(list(SERIES)[:-1]))
    return rt.run_redteam(inp)


def test_run_redteam_sorted_and_issues(report: rt.RedTeamReport) -> None:
    sev = [f.severity for f in report.findings]
    assert sev == sorted(sev, key=["high", "medium", "low"].index)
    assert report.skipped == ["ACTIVITY_CLIFF", "KNOWN_SCAFFOLD"]  # no cliffs/novelty input in this fixture
    codes = {i.code for i in report.issues}
    assert {"REDTEAM_BROADER_THAN_VARIANT", "REDTEAM_INACTIVE_IN_SCOPE", "REDTEAM_EXAMPLE_WITHOUT_ASSAY"} <= codes
    assert report.counts()["high"] == len(report.by_detector("BROADER_THAN_VARIANT"))


def test_run_redteam_reports_skipped_and_never_crashes(vset) -> None:
    broken = rt.RedTeamInput(claims=[Claim(number=1, text="A compound.")], spec=vset.specs["medium"],
                             inactive=[object()])  # not an InactiveFinding -> detector fails, report survives
    rep = rt.run_redteam(broken)
    assert "UNSUPPORTED_CLASS" in rep.skipped and "INACTIVE_IN_SCOPE" in rep.skipped
    assert any(i.code == "REDTEAM_DETECTOR_FAILED" for i in rep.issues)


def test_markdown(report: rt.RedTeamReport) -> None:
    md = rt.to_markdown(report)
    assert md.startswith("# Examiner Objections")
    assert rt.DISCLAIMER in md and "not legal advice" in md
    assert md.index("## Severity: high") < md.index("## Severity: medium") < md.index("## Severity: low")
    rendered = rt.to_markdown(report, render=lambda t: t.replace("{{cmpd:s14}}", "14"))
    assert "compound 14" in rendered


def test_docx_appendix(report: rt.RedTeamReport, tmp_path: Path) -> None:
    doc = Document()
    doc.add_heading("Claims", level=1)
    rt.add_docx_section(doc, report)
    path = tmp_path / "draft.docx"
    doc.save(path)
    d = Document(path)
    heads = [p.text for p in d.paragraphs if p.style.name.startswith("Heading")]
    assert heads[:2] == ["Claims", "Examiner Objections (drafting aid)"]
    assert any(rt.DISCLAIMER == p.text for p in d.paragraphs)
    rows = sum(len(t.rows) - 1 for t in d.tables)
    assert rows == len(report.findings)
    assert rt.write_docx(report, tmp_path / "only.docx").exists()


# ------------------------------------------------------------------------------------ LLM rephrasing
def _client(tmp_path: Path, fn) -> llm.LLMClient:
    return llm.LLMClient(llm.FakeProvider(fn), "fake", tmp_path)


def test_rephrase_keeps_findings_and_accepts_faithful_text(report, tmp_path: Path) -> None:
    def echo(messages):
        body = messages[-1]["content"].split(":\n", 1)[1]
        return "The Office notes the following. " + body
    out = rt.rephrase(report, _client(tmp_path, echo))
    assert len(out.findings) == len(report.findings)
    assert [f.detector for f in out.findings] == [f.detector for f in report.findings]
    assert all(f.rephrased and f.rephrased.startswith("The Office notes") for f in out.findings)
    assert report.findings[0].rephrased is None  # original untouched


def test_rephrase_rejects_changed_numbers(report, tmp_path: Path) -> None:
    out = rt.rephrase(report, _client(tmp_path, lambda m: "The claims lack support in 99 examples."))
    assert all(f.rephrased is None for f in out.findings)
    assert any(i.code == "REDTEAM_REPHRASE_REJECTED" for i in out.issues)
    assert len(out.findings) == len(report.findings)
