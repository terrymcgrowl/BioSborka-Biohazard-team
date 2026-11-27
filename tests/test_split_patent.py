"""Tests for tools/split_patent.py (task A1).

Run from the repo root:  pytest tests/test_split_patent.py -q
The whole suite works offline; the one OPSIN test is skipped without Java.
"""
from __future__ import annotations

import csv
import json
import shutil
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from tools import split_patent as sp  # noqa: E402

FIXTURE = ROOT / "tests" / "data" / "mini_patent.txt"

# Offline stand-in for OPSIN: cleaned name -> SMILES (real, trivially checkable structures).
NAME2SMILES = {
    "N-(4-hydroxyphenyl)acetamide": "CC(=O)Nc1ccc(O)cc1",
    "ethyl 1-methyl-1H-pyrrole-2-carboxylate": "CCOC(=O)c1cccn1C",
}


class DictConverter:
    def to_smiles(self, name: str):
        return NAME2SMILES.get(name)


class NoConverter:
    def to_smiles(self, name: str):
        return None


@pytest.fixture(scope="module")
def fixture_text() -> str:
    return sp.load_patent_text(FIXTURE)


def read_all_text(folder: Path) -> dict[str, str]:
    """Read every .txt/.csv/.docx/.xlsx/.sdf under folder into {relative_path: text}."""
    out: dict[str, str] = {}
    for p in sorted(folder.rglob("*")):
        if not p.is_file():
            continue
        rel = str(p.relative_to(folder))
        if p.suffix in {".txt", ".csv", ".sdf", ".json", ".md"}:
            out[rel] = p.read_text(encoding="utf-8")
        elif p.suffix == ".docx":
            import docx

            d = docx.Document(str(p))
            out[rel] = "\n".join(par.text for par in d.paragraphs)
        elif p.suffix == ".xlsx":
            import openpyxl

            wb = openpyxl.load_workbook(p)
            rows = []
            for ws in wb.worksheets:
                for row in ws.iter_rows(values_only=True):
                    rows.append("\t".join("" if v is None else str(v) for v in row))
            out[rel] = "\n".join(rows)
    return out


# --------------------------------------------------------------------------- cleaning
def test_clean_text_removes_page_noise_and_control_chars():
    raw = "line a\r\n7\r\n\r\nWO 2099/000001 PCT/XX2022/000001\r\nline b\x02c\x0c\r\n"
    out = sp.clean_text(raw)
    assert "WO 2099" not in out
    assert "\r" not in out and "\x02" not in out and "\x0c" not in out
    assert "line b-c" in out
    assert "\n7\n" not in out  # the page number that preceded the running header is gone


def test_clean_text_maps_greek_lookalikes():
    assert sp.clean_text("0<Α<50; 50<Β<1,000") == "0<A<50; 50<B<1,000"


@pytest.mark.parametrize(
    "bad,good",
    [
        ("ethyl l-methyl-lH-pyrrole-2-carboxylate", "ethyl 1-methyl-1H-pyrrole-2-carboxylate"),
        ("4-cyclopropyl-6-methoxy-5-(tetramethyl\x02l,3,2-dioxaborolan-2-yl)pyrimidine",
         "4-cyclopropyl-6-methoxy-5-(tetramethyl-1,3,2-dioxaborolan-2-yl)pyrimidine"),
        ("6-chloro-l-(4-(5-methyl-3-(trifluoromethyl)-lH-pyrazol-l-yl)benzyl)-lH-pyrazolo[4,3-c]pyridine",
         "6-chloro-1-(4-(5-methyl-3-(trifluoromethyl)-1H-pyrazol-1-yl)benzyl)-1H-pyrazolo[4,3-c]pyridine"),
    ],
)
def test_fix_ocr_name_repairs_locants(bad, good):
    assert sp.fix_ocr_name(bad) == good


@pytest.mark.parametrize(
    "ok",
    ["N-(4-hydroxyphenyl)acetamide", "methyl 4-aminobenzoate", "ethyl 1-methyl-1H-pyrrole-2-carboxylate",
     "cyclohexyl-2-methylpropan-1-ol", "1-methylethyl 4-(chloromethyl)benzoate"],
)
def test_fix_ocr_name_leaves_good_names_alone(ok):
    assert sp.fix_ocr_name(ok) == ok


def test_looks_like_name():
    assert sp.looks_like_name("N-(4-hydroxyphenyl)acetamide")
    assert sp.looks_like_name("ethyl 1-methyl-1H-pyrrole-2-carboxylate")
    assert not sp.looks_like_name("To a solution of 4-aminophenol (0.5 g) in water was added acetic anhydride.")
    assert not sp.looks_like_name("LCMS: Retention time: 0.9 min, (M+H)+ = 152.1, method A.")
    assert not sp.looks_like_name("Example B3: Synthesis of Compound 1")


# --------------------------------------------------------------------------- HTML
def test_html_to_text_google_patents_layout():
    html = """<html><body>
    <section itemprop="description">
      <heading>SUMMARY</heading>
      <div class="description-paragraph" num="0002">In one aspect described herein is a compound.</div>
      <heading>INCORPORATION BY REFERENCE</heading>
      <div class="description-paragraph" num="0003">All publications are incorporated.</div>
      <table><tr><td>Example No.</td><td>Target X IC50 (nM)</td></tr>
             <tr><td>3</td><td></td></tr></table>
    </section>
    <section itemprop="claims">
      <div class="claim" num="1"><div class="claim-text">1. A compound of Formula (I).</div></div>
      <div class="claim" num="2"><div class="claim-text">2. The compound of claim 1.</div></div>
    </section></body></html>"""
    txt = sp.html_to_text(html)
    lines = [ln.strip() for ln in txt.splitlines()]
    assert "SUMMARY" in lines
    assert "[0002] In one aspect described herein is a compound." in lines
    assert "3 | " in " ".join(lines) or "3 |" in " ".join(lines)  # table cells keep their column positions
    assert "CLAIMS" in lines
    assert "1. A compound of Formula (I)." in lines
    assert "2. The compound of claim 1." in lines


# --------------------------------------------------------------------------- examples
def test_split_examples_kinds_and_ocr_labels(fixture_text):
    doc = sp.parse_document(fixture_text)
    blocks = sp.split_examples(doc.paras)
    summary = [(b.label, b.kind, b.subject) for b in blocks]
    assert summary == [
        ("A1", "bio", None),
        ("A2", "bio", None),
        ("B1", "method", None),
        ("B2", "intermediate", "A"),
        ("B3", "compound", "1"),
        ("B4", "compound", "2"),
    ]
    assert blocks[0].label_raw == "Al"  # OCR label is preserved for traceability
    comp1 = blocks[4]
    assert comp1.intermediate_refs == ["A"]
    assert "It is understood" not in blocks[-1].text  # trailing boilerplate is not part of the last example


def test_ocr_garbled_example_label_is_fixed_by_title():
    text = "[0001] Example BH: Synthesis of Compound 4\n[0002] 4-aminophenol\n"
    doc = sp.parse_document(text)
    (b,) = sp.split_examples(doc.paras)
    assert (b.label, b.kind, b.subject) == ("B11", "compound", "4")


def test_final_name_and_ms(fixture_text):
    doc = sp.parse_document(fixture_text)
    blocks = {b.subject: b for b in sp.split_examples(doc.paras) if b.kind == "compound"}
    assert sp.extract_final_name(blocks["1"]) == "N-(4-hydroxyphenyl)acetamide"
    assert sp.extract_final_name(blocks["2"]) == "ethyl 1-methyl-1H-pyrrole-2-carboxylate"
    assert sp.extract_ms(blocks["1"]) == pytest.approx(152.1)
    assert sp.extract_ms(blocks["2"]) == pytest.approx(154.1)


# --------------------------------------------------------------------------- activity table
def test_activity_single_value_row_is_flagged_not_guessed(fixture_text):
    doc = sp.parse_document(fixture_text)
    t = sp.parse_activity(doc.lines)
    assert t.assays == ["Target X", "Cell-Y"]
    assert t.rows["1"] == {"Target X": "A", "Cell-Y": "B"}
    assert t.rows["2"] == {"Target X": None, "Cell-Y": None}
    assert [i["code"] for i in t.issues] == ["ambiguous_single_value"]
    assert t.issues[0]["example"] == "2" and t.issues[0]["value"] == "C"
    assert t.bins == {"A": (0.0, 50.0), "B": (50.0, 1000.0), "C": (1000.0, 10000.0), "D": (10000.0, None)}
    assert t.unit == "nM"


def test_activity_single_value_column_override(fixture_text):
    t = sp.parse_activity(sp.parse_document(fixture_text).lines, single_value_column="Target X")
    assert t.rows["2"] == {"Target X": "C", "Cell-Y": None}
    assert t.issues == []


def test_activity_pipe_rows_keep_column_positions():
    lines = ["Table 2:", "Target X IC50 (nM) Cell^Y IC50 (nM)", "3 |  | B", "4 | C | ",
             "[0008] IC50 (nM): 0<A<50; 50<B<1,000; 1,000<C<10,000; 10,000<D"]
    t = sp.parse_activity(lines)
    assert t.rows["3"] == {"Target X": None, "Cell-Y": "B"}
    assert t.rows["4"] == {"Target X": "C", "Cell-Y": None}
    assert t.issues == []


def test_class_to_interval_string():
    bins = {"A": (0.0, 50.0), "B": (50.0, 1000.0), "D": (10000.0, None)}
    assert sp.class_to_interval("A", bins) == "<50"
    assert sp.class_to_interval("B", bins) == "50-1000"
    assert sp.class_to_interval("D", bins) == ">10000"


# --------------------------------------------------------------------------- build (clean)
@pytest.fixture()
def clean_out(tmp_path, fixture_text):
    out = tmp_path / "clean"
    report = sp.build_dataset(fixture_text, out, converter=DictConverter(), patent_id="MINI")
    return out, report


def test_build_clean_layout(clean_out):
    out, report = clean_out
    files = {str(p.relative_to(out)) for p in out.rglob("*") if p.is_file()}
    for must in [
        "inputs/structures.sdf",
        "inputs/activity.csv",
        "inputs/synthesis/compound_01.txt",
        "inputs/synthesis/compound_02.txt",
        "inputs/synthesis/intermediate_A.txt",
        "inputs/bio_protocols/A1.txt",
        "inputs/bio_protocols/A2.txt",
        "gold/claims.txt",
        "gold/summary.txt",
        "gold/markush.txt",
        "gold/mapping.json",
        "gold/qa_report.json",
    ]:
        assert must in files, must
    assert report["n_compounds"] == 2


def test_build_clean_structures_and_mapping(clean_out):
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey

    out, _ = clean_out
    mapping = json.loads((out / "gold" / "mapping.json").read_text(encoding="utf-8"))
    mols = [m for m in Chem.SDMolSupplier(str(out / "inputs" / "structures.sdf")) if m is not None]
    assert len(mols) == 2
    sdf_keys = {MolToInchiKey(m) for m in mols}
    assert sdf_keys == {c["inchikey"] for c in mapping["compounds"]}
    c1 = mapping["compounds"][0]
    assert c1["patent_number"] == 1 and c1["example_label"] == "B3"
    assert c1["name"] == "N-(4-hydroxyphenyl)acetamide"
    assert c1["ms_check"]["ok"] is True
    assert mapping["code_to_patent_number"]["Compound 1"] == 1


def test_build_clean_activity_csv_never_invents_values(clean_out):
    out, report = clean_out
    rows = list(csv.reader((out / "inputs" / "activity.csv").read_text(encoding="utf-8").splitlines()))
    assert rows[0] == ["Example No.", "Target X IC50 (nM)", "Cell-Y IC50 (nM)"]
    assert rows[1] == ["1", "<50", "50-1000"]
    assert rows[2] == ["2", "", ""]  # ambiguous single value stays empty
    assert any(i["code"] == "ambiguous_single_value" for i in report["issues"])


def test_gold_never_leaks_into_inputs(clean_out):
    out, _ = clean_out
    inputs = read_all_text(out / "inputs")
    blob = "\n".join(inputs.values())
    gold = read_all_text(out / "gold")
    assert "The compound of claim 1, wherein R is hydrogen" in gold["claims.txt"]
    assert "In one aspect described herein is a compound of Formula (I)" in gold["summary.txt"]
    assert "disclosure provides a compound represented by Formula (I)" in gold["markush.txt"]
    for needle in ["The compound of claim 1", "In one aspect described herein", "Formula (I)", "WHAT IS CLAIMED"]:
        assert needle not in blob, needle


def test_synthesis_text_is_cleaned_but_faithful(clean_out):
    out, _ = clean_out
    txt = (out / "inputs" / "synthesis" / "compound_02.txt").read_text(encoding="utf-8")
    assert "ethyl 1-methyl-1H-pyrrole-2-carboxylate" in txt
    assert "[0023]" not in txt and "\x02" not in txt
    assert "(M+H)+ = 154.1" in txt  # analytics are copied verbatim


def test_missing_structures_are_reported_not_invented(tmp_path, fixture_text):
    out = tmp_path / "x"
    report = sp.build_dataset(fixture_text, out, converter=NoConverter(), patent_id="MINI")
    assert report["n_compounds"] == 2
    assert {i["code"] for i in report["issues"]} >= {"name_not_resolved"}
    sdf = (out / "inputs" / "structures.sdf").read_text(encoding="utf-8")
    assert "$$$$" not in sdf


def test_smiles_override_beats_converter(tmp_path, fixture_text):
    smi = tmp_path / "s.csv"
    smi.write_text("compound,smiles\n1,CC(=O)Nc1ccc(O)cc1\n2,CCOC(=O)c1cccn1C\n", encoding="utf-8")
    out = tmp_path / "o"
    rep = sp.build_dataset(fixture_text, out, converter=NoConverter(), smiles_override=sp.read_smiles_csv(smi),
                           patent_id="MINI")
    assert not any(i["code"] == "name_not_resolved" for i in rep["issues"])
    assert rep["n_structures"] == 2


def test_ms_mismatch_is_flagged(tmp_path, fixture_text):
    class WrongConverter:
        def to_smiles(self, name):
            return "CCO"  # ethanol: does not match the reported LCMS

    rep = sp.build_dataset(fixture_text, tmp_path / "o", converter=WrongConverter(), patent_id="MINI")
    assert sum(i["code"] == "ms_mismatch" for i in rep["issues"]) == 2


# --------------------------------------------------------------------------- build (messy)
@pytest.fixture()
def messy_out(tmp_path, fixture_text):
    out = tmp_path / "messy"
    rep = sp.build_dataset(fixture_text, out, converter=DictConverter(), messy=True, seed=3, patent_id="MINI")
    return out, rep


def test_messy_uses_mixed_formats_and_split_tables(messy_out):
    out, _ = messy_out
    suffixes = {p.suffix for p in (out / "inputs").rglob("*") if p.is_file()}
    assert {".xlsx", ".csv", ".docx", ".txt", ".sdf"} <= suffixes
    activity_files = [p for p in (out / "inputs").glob("activity*") if p.is_file()]
    assert len(activity_files) >= 2  # the assay table is split over several files


def test_messy_codes_differ_between_files_and_all_resolve(messy_out):
    out, rep = messy_out
    mapping = json.loads((out / "gold" / "mapping.json").read_text(encoding="utf-8"))
    for c in mapping["compounds"]:
        used = [v for k, v in c["codes"].items() if v]
        assert len(set(used)) >= 3, c["codes"]
    flat = mapping["code_to_patent_number"]
    assert set(flat.values()) == {1, 2}
    texts = read_all_text(out / "inputs")
    for code in flat:
        assert any(code in t for t in texts.values()), code
    # none of the plain patent codes ("Compound 1") leaks in: codes are internal ones
    assert "Compound 1" not in "\n".join(texts.values())


def test_messy_has_name_only_rows(messy_out):
    out, _ = messy_out
    mapping = json.loads((out / "gold" / "mapping.json").read_text(encoding="utf-8"))
    name_only = [c for c in mapping["compounds"] if c["name_only_in"]]
    assert name_only, "at least one compound must be referenced by name only"
    texts = read_all_text(out / "inputs")
    for c in name_only:
        f = c["name_only_in"][0]
        assert c["name"] in texts[f]


def test_messy_inlines_intermediates(messy_out):
    out, _ = messy_out
    blob = "\n".join(read_all_text(out / "inputs" / "synthesis").values())
    assert blob.count("4-nitrophenol") == 1  # intermediate text present once; compound 2 does not use it


def test_messy_is_deterministic_for_same_seed(tmp_path, fixture_text):
    a, b, c = tmp_path / "a", tmp_path / "b", tmp_path / "c"
    sp.build_dataset(fixture_text, a, converter=DictConverter(), messy=True, seed=5, patent_id="MINI")
    sp.build_dataset(fixture_text, b, converter=DictConverter(), messy=True, seed=5, patent_id="MINI")
    sp.build_dataset(fixture_text, c, converter=DictConverter(), messy=True, seed=6, patent_id="MINI")
    ta, tb, tc = read_all_text(a), read_all_text(b), read_all_text(c)
    assert ta == tb
    assert json.loads(ta["gold/mapping.json"])["compounds"] != json.loads(tc["gold/mapping.json"])["compounds"]


# --------------------------------------------------------------------------- CLI / OPSIN
def test_cli_with_smiles_csv(tmp_path):
    smi = tmp_path / "s.csv"
    smi.write_text("compound,smiles\n1,CC(=O)Nc1ccc(O)cc1\n2,CCOC(=O)c1cccn1C\n", encoding="utf-8")
    out = tmp_path / "cli"
    rc = sp.main(["--patent", str(FIXTURE), "--out", str(out), "--smiles-csv", str(smi),
                  "--patent-id", "MINI", "--no-opsin"])
    assert rc == 0
    assert (out / "inputs" / "structures.sdf").exists()


@pytest.mark.skipif(not sp.opsin_available(), reason="Java/py2opsin not available")
def test_real_opsin_roundtrip():
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey

    smi = sp.OpsinConverter().to_smiles("N-(4-hydroxyphenyl)acetamide")
    assert smi is not None
    assert MolToInchiKey(Chem.MolFromSmiles(smi)) == MolToInchiKey(Chem.MolFromSmiles("CC(=O)Nc1ccc(O)cc1"))
