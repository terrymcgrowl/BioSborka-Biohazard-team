"""Real-data benchmark helpers: the MoleculeACE reader/series picker and the claims comparison."""
import csv
import json

from tools import benchmark as B
from tools import build_real_sets as R
from tools import claims_vs_patent as C

PATENT = """
                              CLAIMS

WHAT IS CLAIMED IS:

   1. A compound having the structure of Formula (I), or a salt thereof,
      wherein,
      X1 is N or CR1;
      each of R1, R3, and R7 is independently selected from hydrogen, halo, optionally
          substituted C1-6 alkyl;
      ring A is phenyl or monocyclic heteroaryl;
      m is 1, 2, 3, or 4.

   2. The compound of claim 1, or a salt thereof, wherein X1 is N.

   3. A pharmaceutical composition comprising the compound of claim 1.
"""


def test_every_data_package_is_discovered():
    assert {"set01", "set02"} <= set(B.DIRS)
    for s in B.DIRS:
        assert (s, "clean") in B.DATASETS


def test_read_source_keeps_published_values(tmp_path):
    p = tmp_path / "CHEMBL1_Ki.csv"
    with p.open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["smiles", "exp_mean [nM]"])
        w.writerow(["c1ccccc1", "12.5"])
        w.writerow(["c1ccccc1C", "not a number"])
        w.writerow(["", "5"])
    assert R.read_source(p) == [("c1ccccc1", 12.5)]


def test_pick_series_needs_a_congeneric_group():
    assert R.pick_series([("c1ccccc1", 1.0), ("CCO", 2.0)], 24) == []


def test_claim_blocks_and_variables():
    claims = C.claim_blocks(PATENT)
    assert len(claims) == 3
    assert C.variables(claims[0]) == ["X1", "R1", "R3", "R7", "ring A", "m"]
    assert {"hydrogen", "halo", "alkyl", "phenyl", "heteroaryl"} <= C.terms_of(claims[0])


def test_compare_reports_measured_numbers(tmp_path):
    rep = tmp_path / "report.json"
    rep.write_text(json.dumps({"markush": {"glossary": {"R1": "hydrogen; halo; C1-6 alkyl"}}}))
    (tmp_path / "claims.txt").write_text("1. A compound of Formula (I)\n\n2. The compound of claim 1\n")
    pat = tmp_path / "wo.txt"
    pat.write_text(PATENT)
    out = tmp_path / "cmp.json"
    C.main(["--report", str(rep), "--patent-text", str(pat), "--coverage", "1.00", "--out", str(out)])
    r = json.loads(out.read_text())
    assert r["real_claims"] == 3 and r["gen_claims"] == 2
    assert r["gen_variables"] == ["R1"] and r["term_overlap"] == 1.0
    assert r["real_examples_covered"] == "1.00"
