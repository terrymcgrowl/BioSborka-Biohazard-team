"""Activity cliffs / Free-Wilson (scope.cliffs), the offline novelty radar and their red-team detectors."""
from __future__ import annotations

import pandas as pd
import pytest

from patentgen.markush import variants as vr
from patentgen.models import AssayResult, Source
from patentgen.novelty import NoveltyHit, NoveltyReport, check_novelty, to_markdown
from patentgen.scope import cliffs as cl

SRC = Source(file="a.csv", location="A1")
# three para-substituted benzamides: Cl and Br are near neighbours, the nitro one is far away.
# min_sim is lowered in the tests: on such small molecules one atom already costs ~0.4 Tanimoto.
MOLS = {"c1": "O=C(N)c1ccc(Cl)cc1", "c2": "O=C(N)c1ccc(Br)cc1", "c3": "O=C(N)c1ccc([N+](=O)[O-])cc1"}
SIM = 0.5


def _res(cid: str, v: float, assay: str = "ic50", unit: str = "nM", rel: str = "=") -> AssayResult:
    return AssayResult(compound_id=cid, assay_id=assay, value=v, unit=unit, relation=rel, source=SRC)


def test_values_nM_converts_units_and_skips_qualified_values():
    vals = cl.values_nM([_res("c1", 1.0, unit="uM"), _res("c2", 10.0, rel=">"), _res("c3", 5.0, assay="other")],
                        "ic50")
    assert vals == pytest.approx({"c1": 1000.0})


def test_values_nM_geomean_of_repeats():
    assert cl.values_nM([_res("c1", 10.0), _res("c1", 1000.0)], "ic50")["c1"] == pytest.approx(100.0)


def test_cliff_found_between_similar_compounds_only():
    out = cl.find_cliffs(MOLS, {"c1": 10.0, "c2": 1000.0, "c3": 5000.0}, min_sim=SIM)
    assert [(c.strong, c.weak) for c in out] == [("c1", "c2")]
    assert out[0].fold == 100.0 and out[0].similarity >= SIM


def test_no_cliff_when_activity_is_close():
    assert cl.find_cliffs(MOLS, {"c1": 10.0, "c2": 20.0}, min_sim=SIM) == []


def test_cliff_names_the_r_position_that_changed():
    table = vr.table_from_frame("c1ccccc1", pd.DataFrame(
        {"smiles": [MOLS["c1"], MOLS["c2"]], "R1": ["Cl[*:1]", "Br[*:1]"], "R2": ["[H][*:2]", "[H][*:2]"]},
        index=["c1", "c2"]))
    c = cl.find_cliffs(MOLS, {"c1": 10.0, "c2": 1000.0}, table=table, min_sim=SIM)[0]
    assert list(c.changes) == ["R1"] and c.changes["R1"] == ("Cl[*:1]", "Br[*:1]")


def _fw_table() -> vr.RGroupTable:
    rows = {"smiles": [MOLS["c1"]] * 6, "R1": ["Cl[*:1]", "Cl[*:1]", "Cl[*:1]", "Br[*:1]", "Br[*:1]", "Br[*:1]"],
            "R2": ["C[*:2]", "CC[*:2]", "C[*:2]", "CC[*:2]", "C[*:2]", "CC[*:2]"]}
    return vr.table_from_frame("c1ccccc1", pd.DataFrame(rows, index=[f"c{i}" for i in range(1, 7)]))


def test_free_wilson_marks_the_weaker_group_negative():
    # the Cl compounds are 100x more potent (lower IC50) than the Br ones; Cl is the reference level
    values = {"c1": 10.0, "c2": 10.0, "c3": 10.0, "c4": 1000.0, "c5": 1000.0, "c6": 1000.0}
    fw = cl.free_wilson(_fw_table(), values)
    r1 = fw.table[fw.table.position == "R1"].set_index("group")["contribution"]
    assert list(r1.index) == ["Br[*:1]"] and r1["Br[*:1]"] < 0
    assert fw.r2 > 0.5 and fw.n_compounds == 6


def test_free_wilson_needs_enough_compounds():
    assert cl.free_wilson(_fw_table(), {"c1": 10.0, "c2": 20.0}) is None


def test_novelty_report_without_the_package(monkeypatch):
    monkeypatch.setitem(__import__("sys").modules, "chembl_gen_check", None)
    rep = check_novelty({"c1": MOLS["c1"]})
    assert rep.status == "unavailable" and "chembl_gen_check" in rep.reason
    assert "Not run" in to_markdown(rep)


def test_novelty_markdown_uses_patent_numbers():
    rep = NoveltyReport("surechembl", [NoveltyHit("c1", True, True, True, 0), NoveltyHit("c2", False, True, True, 2)])
    md = to_markdown(rep, numbers={"c1": 7, "c2": 8}, order=["c2", "c1"])
    assert "1 of 2 example compounds" in md and md.index("| 8 |") < md.index("| 7 |")


def test_redteam_cliff_and_scaffold_detectors(monkeypatch):
    from patentgen.validate import redteam as rt
    from patentgen.markush import core as mk
    spec = mk.MarkushSpec(core_smarts="c1ccccc1", variables={}, glossary={})
    inp = rt.RedTeamInput(claims=[], spec=spec,
                          cliffs=[cl.Cliff("c1", "c2", 0.9, 100.0, {"R1": ("Cl[*:1]", "Br[*:1]")})],
                          novelty=NoveltyReport("surechembl", [NoveltyHit("c1", True, True, True, 0)]))
    f = rt.detect_activity_cliffs(inp)[0]
    assert f.detector == "ACTIVITY_CLIFF" and "R1" in f.evidence and f.numbers["fold"] == 100.0
    g = rt.detect_known_scaffolds(inp)[0]
    assert g.detector == "KNOWN_SCAFFOLD" and g.numbers["n_known"] == 1


def test_redteam_skips_the_new_detectors_without_input():
    from patentgen.validate import redteam as rt
    from patentgen.markush import core as mk
    rep = rt.run_redteam(rt.RedTeamInput(claims=[], spec=mk.MarkushSpec(core_smarts="c1ccccc1", variables={},
                                                                       glossary={})))
    assert {"ACTIVITY_CLIFF", "KNOWN_SCAFFOLD"} <= set(rep.skipped)


def test_claims_tree_parents_and_png(tmp_path):
    from patentgen.models import Claim
    from patentgen.render.claims_tree import parents, plot_claims_tree
    claims = [Claim(number=1, text="A compound of Formula (I)."),
              Claim(number=2, text="The compound of claim 1, wherein R1 is methyl."),
              Claim(number=3, text="The compound of claim 2, wherein R2 is ethyl."),
              Claim(number=4, text="A pharmaceutical composition comprising the compound of claim 1.",
                    depends_on=[1])]
    assert parents(claims) == {1: None, 2: 1, 3: 2, 4: 1}
    out = plot_claims_tree(claims, tmp_path / "t.png")
    assert out.exists() and out.stat().st_size > 1000
