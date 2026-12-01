"""A2 end-to-end on the A1 test package (set 01): everything ingested must agree with gold/."""
import json
import re
from pathlib import Path

import pytest

from patentgen.ingest import ingest_folder
from patentgen.llm import FakeProvider, LLMClient

ROOT = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285"
MODES = ["clean", "messy"]
ASSAY = {"usp1_ic50": "USP1", "mda_mb_436_ic50": "MDA-MB-436"}


def gold(mode):
    return {n: json.loads((ROOT / mode / "gold" / n).read_text(encoding="utf-8"))
            for n in ("mapping.json", "activity_classes.json")}


def number(ref, g):
    m = g["mapping.json"]
    if ref in m["code_to_patent_number"]:
        return m["code_to_patent_number"][ref]
    hits = [c["patent_number"] for c in m["compounds"] if c["name"] == ref]
    return hits[0] if len(hits) == 1 else None


def expected(letter, bins):
    lo, hi = bins[letter]
    if hi is None:
        return ">", lo, None
    if lo == 0:
        return "<", hi, None
    return "range", lo, hi


@pytest.fixture(scope="module", params=MODES)
def ingested(request):
    mode = request.param
    return mode, ingest_folder(ROOT / mode / "inputs"), gold(mode)


def test_no_errors_and_gold_is_never_read(ingested):
    mode, res, g = ingested
    assert [i for i in res.issues if i.severity == "error"] == []
    assert not any("gold" in f for f in res.files)


def test_structures_match_gold_inchikeys(ingested):
    _, res, g = ingested
    keys = {c["inchikey"] for c in g["mapping.json"]["compounds"]}
    assert {c.inchikey for c in res.compounds} == keys and len(res.compounds) == 12


def test_sdf_codes_resolve_to_the_right_compound(ingested):
    _, res, g = ingested
    by_key = {c["inchikey"]: c["patent_number"] for c in g["mapping.json"]["compounds"]}
    for c in res.compounds:
        for code in c.source_codes:
            assert number(code, g) == by_key[c.inchikey]


def test_every_activity_value_agrees_with_gold(ingested):
    _, res, g = ingested
    bins = {k: tuple(v) for k, v in g["activity_classes.json"]["bins"].items()}
    classes = g["activity_classes.json"]["classes"]
    seen = 0
    for r in res.results:
        n = number(r.compound_ref, g)
        assert n is not None, r.compound_ref
        letter = classes[str(n)][ASSAY[r.assay_id]]
        rel, v, vmax = expected(letter, bins)
        assert (r.relation, r.value, r.value_max, r.unit) == (rel, v, vmax, "nM"), (r.compound_ref, r.assay_id)
        seen += 1
    assert seen == 21  # 12 USP1 + 9 MDA-MB-436 (compounds 4, 6, 12 were not tested on cells)


def test_name_only_compounds_are_still_resolvable(ingested):
    mode, res, g = ingested
    if mode != "messy":
        pytest.skip("only the messy package has name-only rows")
    named = [r for r in res.results if not re.search(r"\d", r.compound_ref[:4])]
    assert named, "messy set must contain at least one row identified by name only"


def test_synthesis_records_cover_all_compounds(ingested):
    _, res, g = ingested
    nums = {number(s.compound_ref, g) for s in res.syntheses if not s.compound_ref.startswith("Intermediate")}
    assert nums == set(range(1, 13))
    names = {c["patent_number"]: c["name"] for c in g["mapping.json"]["compounds"]}
    for s in res.syntheses:
        if s.compound_ref.startswith("Intermediate"):
            assert s.analytics["block_kind"] == "intermediate"
            continue
        assert names[number(s.compound_ref, g)] in s.text
        assert s.source.file and s.source.location


def test_protocols(ingested):
    _, res, _ = ingested
    assert len(res.protocols) == 3 and all(p.text for p in res.protocols)
    assert len({p.id for p in res.protocols}) == 3


def test_llm_extraction_is_verified_on_real_blocks(ingested):
    mode, _, _ = ingested

    def responder(messages):
        user = messages[-1]["content"]
        pcts = re.findall(r"(\d+(?:\.\d+)?)\s*%", user)
        return json.dumps({"compound_ref": None, "yield_pct": float(pcts[-1]) if pcts else 77.7, "analytics": {}})

    llm = LLMClient(FakeProvider(responder), "m", Path("/tmp/a2_cache"))
    res = ingest_folder(ROOT / mode / "inputs", llm=llm)
    ys = [s.yield_pct for s in res.syntheses if s.yield_pct is not None]
    assert ys and all(0 <= y <= 100 for y in ys)
    assert not any(y == 77.7 for y in ys)  # a value absent from the text never gets through


def test_to_draft_validates(ingested):
    _, res, _ = ingested
    d = res.to_draft()
    assert len(d.compounds) == 12 and len(d.results) == 21 and len(d.protocols) == 3


def test_gold_folder_is_skipped_if_passed_by_mistake(tmp_path):
    import shutil
    shutil.copytree(ROOT / "clean", tmp_path / "pkg")
    res = ingest_folder(tmp_path / "pkg")
    assert not any(f.startswith("gold") for f in res.files)
    assert any(i.code == "gold_folder_skipped" for i in res.issues)
