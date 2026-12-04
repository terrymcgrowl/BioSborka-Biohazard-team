"""Excel/CSV ingest -> AssayResult.

Heuristics first (title rows, multi-row headers, merged cells, id column, assay columns, units, replicate columns).
The LLM is asked for the column mapping ONLY when the heuristics fail, and its answer is verified against the data;
it never touches values. Compound references are copied as written (whitespace trimmed only).
"""
from __future__ import annotations

import csv
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from patentgen.ingest.values import ParsedValue, UNIT_MAP, detect_decimal_comma, normalize_unit, parse_value
from patentgen.models import AssayResult, Source, ValidationIssue

CODE_RE = re.compile(
    r"(?:(?:intermediate|compound|cmpd|cpd|example|ex|ism|соединение|пример)[\s.\-_#:№]*[\w\-.]*\d[\w\-.]*|"
    r"[A-Za-z]{1,6}[-_ ]?\d{1,5}|\d{1,5}(?:\.0+)?)", re.I)
HEADER_KW = re.compile(
    r"(compound|cmpd|code|\bid\b|name|example|\bno\.?|number|sample|assay|ic\s*50|ec\s*50|\bki\b|\bkd\b|gi\s*50|cc\s*50|"
    r"inhibition|activity|class|unit|\(\s*(?:[nuµμpm]M|нМ|мкМ|%)\s*\)|\bn\b|results?|соединен|пример|код|название|"
    r"активн|\bнм\b)", re.I)
ID_KW = re.compile(r"(compound|cmpd|code|\bid\b|name|example|^no\.?$|number|соединен|пример|код|название)", re.I)
ASSAY_KW = re.compile(r"(ic\s*50|ec\s*50|\bki\b|\bkd\b|gi\s*50|cc\s*50|inhibition|activity|viability|class|"
                      r"\(\s*(?:[nuµμpm]M|нМ|мкМ|%)\s*\)|%)", re.I)
NOT_ASSAY_KW = re.compile(r"\b(mw|mol\.?\s*weight|m/z|mass|purity|batch|yield|retention|logp|tpsa|smiles|date|"
                          r"vendor|supplier|comment|note|lot)\b", re.I)
N_COL_RE = re.compile(r"(^|\s)(n|replicates?|n=)\s*$", re.I)
SD_COL_RE = re.compile(r"\b(sd|stdev|st\.?\s*dev|sem|±)\b", re.I)

COLUMN_MAP_SCHEMA = {
    "type": "object",
    "properties": {
        "id_column": {"type": "integer"},
        "assay_columns": {"type": "array", "items": {
            "type": "object",
            "properties": {"column": {"type": "integer"}, "assay": {"type": "string"},
                           "unit": {"type": ["string", "null"]}},
            "required": ["column", "assay", "unit"], "additionalProperties": False}},
    },
    "required": ["id_column", "assay_columns"], "additionalProperties": False}
MAP_SYSTEM = ("You map the columns of a spreadsheet of chemistry/biology results. Return only JSON matching the "
              "schema. Column numbers are 0-based. Never infer, correct or invent values, names or units: use only "
              "what is written in the table.")


@dataclass
class TableReport:
    file: str
    sheet: str
    id_column: Optional[int] = None
    assay_columns: list[dict[str, Any]] = field(default_factory=list)
    n_rows: int = 0
    n_blank: int = 0
    method: str = "heuristic"  # heuristic | llm | none


# ------------------------------------------------------------------ reading
def _cell_str(v: object) -> str:
    if v is None:
        return ""
    if isinstance(v, bool):
        return str(v)
    if isinstance(v, int):
        return str(v)
    if isinstance(v, float):
        return str(int(v)) if v.is_integer() else repr(v)
    return str(v)


def read_grid(path: str | Path) -> dict[str, list[list[str]]]:
    """sheet name -> rows of strings. CSV/TSV: one sheet named ''. Horizontal merges are filled."""
    path = Path(path)
    if path.suffix.lower() in {".xlsx", ".xlsm"}:
        import openpyxl

        wb = openpyxl.load_workbook(path, data_only=True)
        out: dict[str, list[list[str]]] = {}
        for ws in wb.worksheets:
            rows = [[_cell_str(c) for c in r] for r in ws.iter_rows(values_only=True)]
            for rng in ws.merged_cells.ranges:
                if rng.min_row == rng.max_row:
                    val = rows[rng.min_row - 1][rng.min_col - 1]
                    for c in range(rng.min_col, rng.max_col + 1):
                        rows[rng.min_row - 1][c - 1] = val
            out[ws.title] = rows
        return out
    text = path.read_text(encoding="utf-8-sig", errors="replace")
    head = [ln for ln in text.splitlines()[:8] if ln.strip()]
    delim = ","
    for d in ("\t", ";", ","):  # first delimiter that splits every line into the same number (>=2) of fields
        counts = {len(next(csv.reader([ln], delimiter=d))) for ln in head}
        if len(counts) == 1 and min(counts) >= 2:
            delim = d
            break
    return {"": [list(r) for r in csv.reader(text.splitlines(), delimiter=delim)]}


def col_letter(j: int) -> str:
    s, j = "", j + 1
    while j:
        j, r = divmod(j - 1, 26)
        s = chr(65 + r) + s
    return s


_SUBSUP_DIGITS = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹", "01234567890123456789")


_MEASURE_ONLY = re.compile(r"^(?:ic|ec|gi|cc)\d+|^k[id]$|^pic\d+$", re.I)
_NOT_A_TARGET = re.compile(r"результат|результаты|данные|results|data|sheet\d*|лист\d*|таблица|table|выгрузка|"
                           r"значени|values?", re.I)


def _qualify(base: str, stem: str, sheet: str) -> str:
    """'IC50' in MDA-MB-436.xlsx -> 'MDA-MB-436 IC50'. A column header that names only the measure says nothing
    about the target, so two files would collapse into one assay. The sheet or file name supplies the target."""
    if not _MEASURE_ONLY.match(base.strip()):
        return base
    for cand in (sheet or "", stem or ""):
        cand = re.sub(r"[_\s]*(?:результат\w*|results?|data|данные)$", "", cand.strip(), flags=re.I).strip(" _-")
        if cand and not _NOT_A_TARGET.fullmatch(cand) and not _MEASURE_ONLY.match(cand):
            return f"{cand} {base}"
    return base


def slug(s: str) -> str:
    # 'IC₅₀' and 'IC50' are the same assay (organizers' table uses subscript digits, their SDF plain ones)
    return re.sub(r"[^\w]+", "_", s.translate(_SUBSUP_DIGITS).lower(), flags=re.U).strip("_") or "assay"


# ------------------------------------------------------------------ structure detection
def _is_codelike(c: str) -> bool:
    return bool(c) and CODE_RE.fullmatch(c.strip()) is not None


def _header_like(row: list[str]) -> bool:
    return any(c.strip() and HEADER_KW.search(c) and not _is_codelike(c)
               and parse_value(c).kind not in ("value", "nd") for c in row)


def _data_like(row: list[str], dc: bool) -> bool:
    cells = [c.strip() for c in row]
    if not any(cells) or _header_like(row):
        return False
    rest = cells[1:]
    if any(parse_value(c, decimal_comma=dc).kind in ("value", "nd") for c in rest if c):
        return True
    if cells[0] and _is_codelike(cells[0]):
        return True
    return bool(cells[0]) and any(parse_value(c).kind == "class" for c in rest if c)


@dataclass
class _Layout:
    first_data: int  # index into rows
    headers: list[str]  # combined header text per column ('' if none)


def find_layout(rows: list[list[str]], dc: bool) -> Optional[_Layout]:
    first = next((i for i, r in enumerate(rows) if _data_like(r, dc)), None)
    if first is None:
        return None
    hdr_rows = [r for r in rows[:first] if sum(1 for c in r if c.strip()) >= 2]
    ncols = max((len(r) for r in rows), default=0)
    filled: list[list[str]] = []
    for k, r in enumerate(hdr_rows):
        r = [c.strip() for c in r] + [""] * (ncols - len(r))
        if k < len(hdr_rows) - 1:  # group rows: carry the label over blank cells to the right
            cur = ""
            for j in range(ncols):
                if r[j]:
                    cur = r[j]
                elif cur:
                    r[j] = cur
        filled.append(r)
    headers = [" ".join(dict.fromkeys(p for p in (fr[j] for fr in filled) if p)) for j in range(ncols)]
    return _Layout(first, headers)


def _unit_and_base(header: str) -> tuple[str, Optional[str]]:
    m = re.search(r"\(\s*([^()]+?)\s*\)\s*$", header)
    if m and normalize_unit(m.group(1)):
        return header[:m.start()].strip(), normalize_unit(m.group(1))
    m = re.search(r",\s*([^\s,]+)\s*$", header)
    if m and normalize_unit(m.group(1)):
        return header[:m.start()].strip(), normalize_unit(m.group(1))
    return header.strip(), None


@dataclass
class _Col:
    j: int
    header: str
    nonblank: int
    measure_frac: float


def _column_stats(rows: list[list[str]], layout: _Layout, dc: bool) -> list[_Col]:
    data = rows[layout.first_data:]
    out = []
    for j, h in enumerate(layout.headers):
        cells = [r[j].strip() for r in data if j < len(r) and r[j].strip()]
        meas = sum(1 for c in cells if parse_value(c, decimal_comma=dc).kind in ("value", "nd", "class"))
        out.append(_Col(j, h, len(cells), meas / len(cells) if cells else 0.0))
    return out


def heuristic_columns(stats: list[_Col]) -> tuple[Optional[int], list[int], dict[int, int], list[int]]:
    """-> (id_col, assay_cols, {n_col: assay_col}, sd_cols). id_col None means: not resolved."""
    n_cols, sd_cols = [], []
    for c in stats:
        if c.header and SD_COL_RE.search(c.header):
            sd_cols.append(c.j)
        elif c.header and N_COL_RE.search(c.header) and c.nonblank:
            n_cols.append(c.j)
    skip = set(n_cols) | set(sd_cols)
    id_col = next((c.j for c in stats if c.j not in skip and c.header and ID_KW.search(c.header) and c.nonblank), None)
    if id_col is None:
        text_cols = [c.j for c in stats if c.j not in skip and c.nonblank and c.measure_frac < 0.5]
        if len(text_cols) == 1:
            id_col = text_cols[0]
    assay_cols = []
    for c in stats:
        if c.j in skip or c.j == id_col or not c.nonblank or c.measure_frac < 0.5:
            continue
        if NOT_ASSAY_KW.search(c.header) and not ASSAY_KW.search(c.header):
            continue
        assay_cols.append(c.j)
    n_map = {}
    for nj in n_cols:
        left = [a for a in assay_cols if a < nj]
        if left:
            n_map[nj] = left[-1]
    return id_col, assay_cols, n_map, sd_cols


# ------------------------------------------------------------------ LLM fallback
def llm_columns(rows: list[list[str]], stats: list[_Col], llm: Any, issues: list[ValidationIssue], rel: str,
                ) -> Optional[tuple[int, list[tuple[int, str, Optional[str]]]]]:
    preview = "\n".join("\t".join(r) for r in rows[:15])
    prompt = f"Schema: {COLUMN_MAP_SCHEMA}. Table (tab-separated, first rows):\n{preview}"
    try:
        ans = llm.complete_json(prompt, COLUMN_MAP_SCHEMA, system=MAP_SYSTEM)
    except Exception as e:  # LLMError or provider failure: never crash ingest
        issues.append(ValidationIssue(severity="warning", code="llm_column_mapping_failed",
                                      message=f"{rel}: {type(e).__name__}", refs=[rel]))
        return None
    ncols = len(stats)
    idc, acs = ans["id_column"], ans["assay_columns"]
    ok = 0 <= idc < ncols and acs and all(0 <= a["column"] < ncols and a["column"] != idc
                                          and stats[a["column"]].measure_frac >= 0.5 for a in acs)
    if not ok:
        return None
    blob = " ".join(" ".join(r) for r in rows).lower()
    res = []
    for a in acs:
        unit = normalize_unit(a["unit"]) if a.get("unit") else None
        if unit and not re.search(rf"(?<![A-Za-z]){re.escape(a['unit'].lower())}(?![A-Za-z])", blob):
            issues.append(ValidationIssue(severity="warning", code="units_not_verified",
                                          message=f"{rel}: unit {a['unit']!r} proposed by the LLM is not in the table",
                                          refs=[rel]))
            unit = None
        res.append((a["column"], a["assay"], unit))
    return idc, res


# ------------------------------------------------------------------ main
def read_table_file(path: str | Path, *, root: Optional[str | Path] = None, llm: Any = None,
                    ) -> tuple[list[AssayResult], list[ValidationIssue], list[TableReport]]:
    path = Path(path)
    rel = path.relative_to(root).as_posix() if root else path.name
    results: list[AssayResult] = []
    issues: list[ValidationIssue] = []
    reports: list[TableReport] = []
    for sheet, rows in read_grid(path).items():
        rows = [r for r in rows]
        if not any(any(c.strip() for c in r) for r in rows):
            continue
        rep = TableReport(file=rel, sheet=sheet, method="none")
        reports.append(rep)
        label = f"{rel}[{sheet}]" if sheet else rel
        dc = detect_decimal_comma(c for r in rows for c in r)
        layout = find_layout(rows, dc)
        if layout is None:
            issues.append(ValidationIssue(severity="error", code="table_columns_unresolved",
                                          message=f"{label}: no data rows recognised", refs=[rel]))
            continue
        stats = _column_stats(rows, layout, dc)
        id_col, assay_cols, n_map, sd_cols = heuristic_columns(stats)
        spec: dict[int, tuple[str, Optional[str]]] = {}
        if id_col is not None and assay_cols:
            rep.method = "heuristic"
            for j in assay_cols:
                base, unit = _unit_and_base(layout.headers[j])
                spec[j] = (base or f"column_{col_letter(j)}", unit)
        elif llm is not None:
            got = llm_columns(rows, stats, llm, issues, label)
            if got:
                id_col, rep.method = got[0], "llm"
                for j, name, unit in got[1]:
                    spec[j] = (name, unit)
                assay_cols, n_map = [j for j, _, _ in got[1]], {}
        if id_col is None or not spec:
            rep.method = "none"
            issues.append(ValidationIssue(severity="error", code="table_columns_unresolved",
                                          message=f"{label}: could not decide which column holds compounds and "
                                                  f"which hold assay values; nothing was imported",
                                          refs=[rel]))
            continue
        # unique assay ids
        ids: dict[int, str] = {}
        for j in assay_cols:
            aid = slug(_qualify(spec[j][0], path.stem, sheet))
            if aid in ids.values():
                aid = f"{aid}_{col_letter(j).lower()}"
                issues.append(ValidationIssue(severity="warning", code="duplicate_assay_name",
                                              message=f"{label}: two columns named like {spec[j][0]!r}", refs=[rel]))
            ids[j] = aid
        rep.id_column = id_col
        rep.assay_columns = [{"column": j, "assay_id": ids[j], "header": layout.headers[j], "unit": spec[j][1]}
                             for j in assay_cols]
        for sj in sd_cols:
            issues.append(ValidationIssue(severity="info", code="sd_column_ignored",
                                          message=f"{label}: column {col_letter(sj)} ({layout.headers[sj]!r}) ignored",
                                          refs=[rel]))
        class_cols: set[int] = set()
        for ri in range(layout.first_data, len(rows)):
            row = rows[ri]
            cells = row + [""] * (len(layout.headers) - len(row))
            ref = cells[id_col].strip()
            if not ref:
                continue
            if sum(1 for c in cells if c.strip()) == 1 and not _is_codelike(ref):
                continue  # footnote / legend line
            rep.n_rows += 1
            for j in assay_cols:
                loc_cell = f"{col_letter(j)}{ri + 1}"
                loc = f"{sheet}!{loc_cell}" if sheet else loc_cell
                pv: ParsedValue = parse_value(cells[j], default_unit=spec[j][1], decimal_comma=dc)
                if pv.kind == "blank":
                    rep.n_blank += 1
                    continue
                n_rep = pv.n_replicates
                for nj, aj in n_map.items():
                    if aj == j and n_rep is None and cells[nj].strip():
                        nv = parse_value(cells[nj])
                        if nv.kind == "value" and nv.value is not None and float(nv.value).is_integer() and nv.value >= 1:
                            n_rep = int(nv.value)
                src = Source(file=rel, location=loc)
                kw: dict[str, Any] = {}
                if pv.kind == "value":
                    kw = dict(relation=pv.relation, value=pv.value, value_max=pv.value_max, unit=pv.unit)
                elif pv.kind == "class":
                    kw = dict(category=pv.raw)
                    if j not in class_cols:
                        class_cols.add(j)
                        issues.append(ValidationIssue(
                            severity="info", code="class_without_bounds",
                            message=f"{label}: column {col_letter(j)} holds class labels without numeric bounds; "
                                    "no numbers were invented", refs=[rel]))
                elif pv.kind == "unparsed":
                    issues.append(ValidationIssue(severity="warning", code="value_unparsed",
                                                  message=f"{label}: {loc_cell} = {pv.raw!r} was not understood; "
                                                          "kept as raw text without a value", refs=[f"{rel}:{loc}"]))
                for note in pv.notes:
                    issues.append(ValidationIssue(
                        severity="warning" if note.endswith("_approximated") else "info", code=note,
                        message=f"{label}: {loc_cell} = {pv.raw!r} ({note})", refs=[f"{rel}:{loc}"]))
                results.append(AssayResult(compound_ref=ref, assay_id=ids[j], n_replicates=n_rep, raw=pv.raw,
                                           source=src, **kw))
    return results, issues, reports
