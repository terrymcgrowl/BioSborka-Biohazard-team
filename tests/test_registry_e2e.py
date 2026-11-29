"""A3 end-to-end on the A1 package: ingest -> registry; every link must agree with gold/mapping.json."""
import json
from collections import Counter
from pathlib import Path

import pytest

from patentgen.ingest import ingest_folder
from patentgen.registry import (accept_candidates, assign_numbers, build_from_ingest, opsin_available, render_placeholders)

ROOT = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285"
pytestmark = pytest.mark.skipif(not opsin_available(), reason="OPSIN/Java not available")


def gold_of(mode):
    return json.loads((ROOT / mode / "gold" / "mapping.json").read_text(encoding="utf-8"))


@pytest.fixture(scope="module", params=["clean", "messy"])
def built(request):
    mode = request.param
    res = ingest_folder(ROOT / mode / "inputs")
    reg = build_from_ingest(res)
    g = gold_of(mode)
    key_to_n = {c["inchikey"]: c["patent_number"] for c in g["compounds"]}
    n_of = {c.id: key_to_n[c.inchikey] for c in reg.compounds}
    # precision before any human decision: nothing may be linked wrongly, and every queued reference must carry
    # exactly one suggestion that is correct (so that one confirmation click resolves it)
    for l in reg.links:
        exp = truth(l.compound_ref, g)
        if l.status == "linked" and exp is not None:
            assert n_of[l.compound_id] == exp, l
    for it in reg.review_queue:
        assert [n_of[c.compound_id] for c in it.candidates] == [truth(it.compound_ref, g)], it
    pending = len(reg.review_queue)
    accepted = accept_candidates(reg)
    assert accepted == pending
    return mode, res, reg, g


def seen_codes(res):
    """Codes that really occur in the ingested data (a code on a table row without values never reaches the registry)."""
    return ({r.compound_ref for r in res.results} | {s.compound_ref for s in res.syntheses}
            | {x for c in res.compounds for x in c.source_codes})


def truth(ref, g):
    m = g["code_to_patent_number"]
    if ref in m:
        return m[ref]
    hits = [c["patent_number"] for c in g["compounds"] if c["name"] == ref]
    return hits[0] if len(hits) == 1 else None


def test_registry_has_12_compounds_and_no_unresolved_work(built):
    mode, _, reg, _ = built
    assert len(reg.compounds) == 12
    assert reg.review_queue == []
    assert [i for i in reg.issues if i.severity == "error"] == []


def test_every_link_points_to_the_right_compound(built):
    _, _, reg, g = built
    key_to_n = {c["inchikey"]: c["patent_number"] for c in g["compounds"]}
    n_of = {c.id: key_to_n[c.inchikey] for c in reg.compounds}
    wrong, checked = [], 0
    for l in reg.links:
        if l.status != "linked":
            continue
        expected = truth(l.compound_ref, g)
        if expected is None:
            continue  # intermediates etc.
        checked += 1
        if n_of[l.compound_id] != expected:
            wrong.append((l.compound_ref, l.source.file, l.method))
    assert wrong == [] and checked >= 24


def test_methods_used_in_each_mode(built):
    mode, _, reg, _ = built
    methods = Counter(l.method for l in reg.links)
    assert methods["code"] > 0 and "fuzzy" not in methods
    if mode == "messy":
        assert methods["structure"] > 0  # anonymous SDF records and name-only rows need structure evidence
        assert 0 < methods["manual"] <= 9  # the other-prefix family (ISM-nnn) was confirmed in one step
    else:
        assert "manual" not in methods


def test_all_records_get_a_compound_id(built):
    _, res, reg, _ = built
    syn, rs = reg.attach(res.syntheses, res.results)
    assert all(r.compound_id for r in rs)
    assert all(s.compound_id for s in syn if s.analytics.get("block_kind") != "intermediate")


def test_codes_are_aggregated_per_compound(built):
    mode, res, reg, g = built
    seen = seen_codes(res)
    key_to_codes = {c["inchikey"]: {v for v in c["codes"].values() if v} & seen for c in g["compounds"]}
    for c in reg.compounds:
        assert key_to_codes[c.inchikey] <= set(c.source_codes), (c.id, c.source_codes)


def test_numbering_is_gapless_and_consistent(built):
    mode, res, reg, g = built
    seen = seen_codes(res)
    nums = assign_numbers(reg, order="source")
    assert sorted(nums.values()) == list(range(1, 13))
    code_to_n = reg.code_to_number()
    key_to_codes = {c["inchikey"]: [v for v in c["codes"].values() if v and v in seen] for c in g["compounds"]}
    for c in reg.compounds:  # all codes of one compound map to one number
        assert {code_to_n[x] for x in key_to_codes[c.inchikey]} == {c.patent_number}
    if mode == "clean":  # clean SDF is in patent order
        assert {c["patent_number"] for c in g["compounds"]} == set(nums.values())
        key_to_pn = {c["inchikey"]: c["patent_number"] for c in g["compounds"]}
        assert all(c.patent_number == key_to_pn[c.inchikey] for c in reg.compounds)


def test_no_source_code_survives_rendering(built):
    _, _, reg, g = built
    assign_numbers(reg, order="source")
    codes = reg.code_to_number()
    text = " ".join(f"Compound {{{{cmpd:{c.id}}}}} was tested." for c in reg.compounds)
    out = render_placeholders(text, reg.numbering, code_to_number=codes)
    assert out.unresolved == [] and out.leftover == []
    stale = render_placeholders("As in " + sorted(codes)[0] + ".", reg.numbering, code_to_number=codes)
    assert stale.leftover or sorted(codes)[0].isdigit()
