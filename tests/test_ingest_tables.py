"""A2: Excel/CSV ingest (headers, id column, qualifiers, LLM fallback only when heuristics fail)."""
import json
from pathlib import Path

import openpyxl
import pytest

from patentgen.ingest.tables import read_table_file
from patentgen.llm import FakeProvider, LLMClient


def csv_file(tmp_path: Path, text: str, name="t.csv") -> Path:
    p = tmp_path / name
    p.write_text(text, encoding="utf-8")
    return p


def by(results):
    return {(r.compound_ref, r.assay_id): r for r in results}


def test_csv_qualifiers_nd_and_blank(tmp_path):
    f = csv_file(tmp_path, "Compound,USP1 IC50 (nM),MDA-MB-436 IC50 (uM)\n"
                           "CPD-1,>10 uM,12 +- 3\nCPD-2,ND,\nCPD-3,0.5,<0.1\n")
    res, issues, reports = read_table_file(f, root=tmp_path)
    r = by(res)
    a = r[("CPD-1", "usp1_ic50")]
    assert (a.relation, a.value, a.unit, a.raw) == (">", 10, "uM", ">10 uM")  # unit in the cell beats the column unit
    assert (a.source.file, a.source.location) == ("t.csv", "B2")
    b = r[("CPD-1", "mda_mb_436_ic50")]
    assert (b.relation, b.value, b.unit) == ("=", 12, "uM")
    nd = r[("CPD-2", "usp1_ic50")]
    assert nd.value is None and nd.raw == "ND"
    assert ("CPD-2", "mda_mb_436_ic50") not in r  # blank cell -> no result
    assert (r[("CPD-3", "mda_mb_436_ic50")].relation, r[("CPD-3", "mda_mb_436_ic50")].value) == ("<", 0.1)
    assert len(res) == 5
    assert reports[0].method == "heuristic" and reports[0].id_column == 0
    assert not [i for i in issues if i.severity == "error"]


def test_xlsx_two_header_rows_with_merged_cells_and_replicates(tmp_path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["", "USP1", None, "MDA-MB-436", None])
    ws.append(["Compound", "IC50 (nM)", "n", "IC50 (nM)", "n"])
    ws.append(["Example 7", 12.5, 3, "50-1000", 2])
    ws.append(["Example 8", ">10000", 3, "ND", None])
    ws.merge_cells("B1:C1")
    ws.merge_cells("D1:E1")
    f = tmp_path / "t.xlsx"
    wb.save(f)
    res, issues, reports = read_table_file(f, root=tmp_path)
    r = by(res)
    a = r[("Example 7", "usp1_ic50")]
    assert (a.value, a.unit, a.n_replicates) == (12.5, "nM", 3)
    assert a.source.location == "Sheet!B3".replace("Sheet", wb.active.title)
    b = r[("Example 7", "mda_mb_436_ic50")]
    assert (b.relation, b.value, b.value_max, b.n_replicates) == ("range", 50, 1000, 2)
    assert r[("Example 8", "mda_mb_436_ic50")].value is None
    assert len(res) == 4  # the 'n' columns are not assays


def test_title_row_above_header(tmp_path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["USP1 results"])
    ws.append(["Compound", "USP1 IC50 (nM)"])
    ws.append(["cmpd 4", "<50"])
    f = tmp_path / "t.xlsx"
    wb.save(f)
    res, issues, _ = read_table_file(f, root=tmp_path)
    assert [(r.compound_ref, r.assay_id, r.relation, r.value) for r in res] == [("cmpd 4", "usp1_ic50", "<", 50)]


def test_name_only_compound_reference_is_kept_verbatim(tmp_path):
    f = csv_file(tmp_path, 'Compound,USP1 IC50 (nM)\n"6-chloro-1H-pyrazolo[4,3-c]pyridine ",50-1000\n7,<50\n')
    res, _, _ = read_table_file(f, root=tmp_path)
    assert [r.compound_ref for r in res] == ["6-chloro-1H-pyrazolo[4,3-c]pyridine", "7"]  # whitespace trimmed only


def test_numeric_ids_from_excel_are_not_floats(tmp_path):
    wb = openpyxl.Workbook()
    ws = wb.active
    ws.append(["Example No.", "USP1 IC50 (nM)"])
    ws.append([1.0, "<50"])
    ws.append([12, "50-1000"])
    f = tmp_path / "t.xlsx"
    wb.save(f)
    res, _, _ = read_table_file(f, root=tmp_path)
    assert [r.compound_ref for r in res] == ["1", "12"]


def test_semicolon_csv_with_decimal_commas(tmp_path):
    f = csv_file(tmp_path, "Соединение;IC50, нМ\nA-1;0,5\nA-2;12,25\n")
    res, _, _ = read_table_file(f, root=tmp_path)
    assert [r.value for r in res] == [0.5, 12.25]
    assert res[0].unit == "нМ" or res[0].unit == "nM"


def test_class_letters_keep_the_label_without_inventing_numbers(tmp_path):
    f = csv_file(tmp_path, "Example No.,Activity class\n1,A\n2,C\n3,\n")
    res, issues, _ = read_table_file(f, root=tmp_path)
    assert [(r.compound_ref, r.value, r.raw, r.category) for r in res] == [("1", None, "A", "A"), ("2", None, "C", "C")]
    assert any(i.code == "class_without_bounds" for i in issues)


def test_junk_value_is_a_warning_not_a_guess(tmp_path):
    f = csv_file(tmp_path, "Compound,USP1 IC50 (nM)\nX1,inactive\nX2,5\n")
    res, issues, _ = read_table_file(f, root=tmp_path)
    junk = [r for r in res if r.compound_ref == "X1"][0]
    assert junk.value is None and junk.raw == "inactive"
    assert [i.code for i in issues if i.severity == "warning"] == ["value_unparsed"]


# ------------------------------------------------------------------ LLM fallback
AMBIGUOUS = "Sample,Vendor,Result (uM)\nS-1,Acme,12\nS-2,Beta,0.5\nS-3,Acme,>10\n"


def llm_with(tmp_path, payload) -> LLMClient:
    return LLMClient(FakeProvider([json.dumps(payload)] * 3), "m", tmp_path / "cache")


def test_heuristics_fail_without_llm_gives_error_and_no_results(tmp_path):
    f = csv_file(tmp_path, "A,B\nx,y\nu,v\n")  # nothing looks like an id column plus assays
    res, issues, reports = read_table_file(f, root=tmp_path)
    assert res == []
    assert [i.code for i in issues if i.severity == "error"] == ["table_columns_unresolved"]


def test_llm_maps_columns_only_when_heuristics_fail(tmp_path):
    f = csv_file(tmp_path, AMBIGUOUS)
    llm = llm_with(tmp_path, {"id_column": 0, "assay_columns": [{"column": 2, "assay": "Cell viability", "unit": "uM"}]})
    res, issues, reports = read_table_file(f, root=tmp_path, llm=llm)
    assert reports[0].method == "llm"
    assert [(r.compound_ref, r.assay_id, r.relation, r.value, r.unit) for r in res] == [
        ("S-1", "cell_viability", "=", 12, "uM"), ("S-2", "cell_viability", "=", 0.5, "uM"),
        ("S-3", "cell_viability", ">", 10, "uM")]


def test_llm_not_called_when_heuristics_succeed(tmp_path):
    f = csv_file(tmp_path, "Compound,USP1 IC50 (nM)\nC1,5\n")
    llm = LLMClient(FakeProvider([]), "m", tmp_path / "cache")  # would raise if called
    res, _, reports = read_table_file(f, root=tmp_path, llm=llm)
    assert len(res) == 1 and reports[0].method == "heuristic"


def test_llm_answer_with_bad_columns_is_rejected(tmp_path):
    f = csv_file(tmp_path, AMBIGUOUS)
    llm = llm_with(tmp_path, {"id_column": 0, "assay_columns": [{"column": 9, "assay": "x", "unit": None}]})
    res, issues, _ = read_table_file(f, root=tmp_path, llm=llm)
    assert res == [] and any(i.code == "table_columns_unresolved" for i in issues)
    # a column that is mostly text cannot be an assay column either
    llm = llm_with(tmp_path, {"id_column": 0, "assay_columns": [{"column": 1, "assay": "vendor", "unit": None}]})
    res, issues, _ = read_table_file(f, root=tmp_path, llm=llm)
    assert res == []
