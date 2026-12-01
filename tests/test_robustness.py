"""Metamorphic robustness checks on copies of set01 (idea from the burokratin team's benchmark):
the same inputs in a different order give the same draft; a swapped LC-MS mass is caught and traced."""
from __future__ import annotations

import re
import shutil
from pathlib import Path

import pytest

from patentgen.pipeline import parse_bins, run
from patentgen.render.sections import _calc_mh

SET01 = Path(__file__).resolve().parents[1] / "data" / "set01_wo2023083285" / "clean" / "inputs"
BINS = parse_bins(["usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000"])


def _run(inputs: Path, out: Path):
    # numbering="synthesis": the default "source" numbering follows SDF order by design
    return run(inputs, out, bins=BINS, numbering="synthesis", log=lambda s: None)


def _copy(tmp_path: Path) -> Path:
    return Path(shutil.copytree(SET01, tmp_path / "inputs"))


@pytest.fixture(scope="module")
def base(tmp_path_factory):
    return _run(SET01, tmp_path_factory.mktemp("base"))


def test_report_has_input_fingerprints(base):
    sha = base.report["input_sha256"]
    assert set(sha) == set(base.report["files"]) and all(len(h) == 64 for h in sha.values())


def test_sdf_record_order_does_not_change_the_draft(base, tmp_path):
    inp = _copy(tmp_path)
    sdf = inp / "structures.sdf"
    blocks = re.findall(r".*?^\$\$\$\$[ \t]*\r?\n", sdf.read_text(), re.M | re.S)
    sdf.write_text("".join(reversed(blocks)))
    res = _run(inp, tmp_path / "out")
    key = lambda r: sorted((c.smiles, c.patent_number) for c in r.draft.compounds)  # noqa: E731
    assert key(res) == key(base)
    # rendered claims (placeholder ids follow SDF position, the numbers they render to must not)
    assert res.outputs["claims"].read_text() == base.outputs["claims"].read_text()


def test_swapped_lcms_mass_is_flagged_with_the_compound_it_fits(base, tmp_path):
    comps = base.draft.compounds
    target = next(c for c in comps if abs(_calc_mh(c.smiles) - 507.2) <= 0.5)  # compound_03.txt final product
    other = next(c for c in comps if c.id != target.id and abs(_calc_mh(c.smiles) - 507.2) > 2)
    assert not [i for i in base.issues if i.code == "MH_MISMATCH" and target.id in i.refs]
    inp = _copy(tmp_path)
    f = inp / "synthesis" / "compound_03.txt"
    f.write_text(f.read_text().replace("(M+H)+ = 507.2", f"(M+H)+ = {_calc_mh(other.smiles):.1f}"))
    res = _run(inp, tmp_path / "out")
    hit = [i for i in res.issues if i.code == "MH_MISMATCH" and i.refs[:1] == [target.id]]
    assert hit and other.id in hit[0].refs
    assert res.report["input_sha256"]["synthesis/compound_03.txt"] != base.report["input_sha256"]["synthesis/compound_03.txt"]
