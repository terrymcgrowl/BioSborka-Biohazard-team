"""Provenance (task K6a): every activity value, yield, [M+H]+ and protocol of a draft with its source file + location.

    trace_rows(draft) -> list[TraceRow]
    add_traceability(docx_path, draft, registry) -> Path   # appendix table + Word comments on activity values

Works on the DOCX written by ``render.docx_export.export_docx`` (it is reopened, nothing in B4 changes).
"""
from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from patentgen.models import PatentDraft, Source

__all__ = ["TraceRow", "trace_rows", "add_traceability", "ACTIVITY_HEADER"]

#: header row of the activity tables written by docx_export._add_activity_tables
ACTIVITY_HEADER = ["Compound No."]  # first header cell of the measured-values table (docx_export)


@dataclass
class TraceRow:
    compound_id: str | None  # None = not compound-specific (assay protocol, unlinked record)
    statement: str
    source: Source

    def where(self) -> str:
        return f"{self.source.file}, {self.source.location}" if self.source.location else self.source.file


def _value(r: Any) -> str:
    if r.value is None:
        return r.raw or "ND"
    v = f"{r.value:g}-{r.value_max:g}" if r.relation == "range" else f"{'' if r.relation == '=' else r.relation}{r.value:g}"
    return f"{v} {r.unit or ''}".strip()


def trace_rows(draft: PatentDraft) -> list[TraceRow]:
    rows: list[TraceRow] = []
    for s in draft.syntheses:
        cid = s.compound_id
        rows.append(TraceRow(cid, f"synthesis procedure ({s.compound_ref or cid})", s.source))
        if s.yield_pct is not None:
            rows.append(TraceRow(cid, f"yield {s.yield_pct:g}%", s.source))
        for mh in s.analytics.get("mh") or []:
            rows.append(TraceRow(cid, f"[M+H]+ found {mh}", s.source))
    for r in draft.results:
        cat = f" (category {r.category})" if r.category else ""
        rows.append(TraceRow(r.compound_id, f"{r.assay_id}: {_value(r)}{cat}", r.source))
    for p in draft.protocols:
        rows.append(TraceRow(None, f"assay protocol '{p.name}'", p.source))
    return rows


def _number(cid: str | None, registry: Any) -> str:
    n = registry.numbering.get(cid) if cid and registry is not None else None
    return str(n) if n else (cid or "-")


def _comment_activity(doc: Any, draft: PatentDraft, registry: Any = None) -> int:
    """Word comment with the source on each value cell of the 'Measured activity values' table
    (docx_export: a row per compound, a column per assay, assays merged by normalized id)."""
    import re
    norm = lambda a: re.sub(r"[^a-z0-9]", "", a.lower())  # noqa: E731
    keys = list(dict.fromkeys(norm(r.assay_id) for r in draft.results))
    first: dict[tuple[str, str], Any] = {}
    for r in draft.results:
        first.setdefault((r.compound_id or r.compound_ref or "?", norm(r.assay_id)), r)
    numbering = dict(getattr(registry, "numbering", {}) or {})
    by_label = {str(numbering.get(c.id, c.patent_number)): c.id for c in draft.compounds
                if numbering.get(c.id, c.patent_number)}
    tables = [t for t in doc.tables if t.rows and t.rows[0].cells[0].text == ACTIVITY_HEADER[0]
              and len(t.columns) == 1 + len(keys)]
    n = 0
    for table in tables[:1]:
        for row in table.rows[1:]:
            label = row.cells[0].text
            cid = by_label.get(label, label)
            for cell, key in zip(row.cells[1:], keys):
                r = first.get((cid, key))
                runs = cell.paragraphs[0].runs
                if r is not None and runs:
                    doc.add_comment(runs, text=f"Source: {TraceRow(None, '', r.source).where()}", author="patentgen")
                    n += 1
    return n


def add_traceability(docx_path: str | Path, draft: PatentDraft, registry: Any = None, *, comments: bool = True) -> Path:
    """Append a 'Traceability appendix' table (patent number, statement, source) to an existing DOCX and,
    if ``comments``, attach the source of each activity value as a Word comment. Saves in place."""
    from docx import Document

    path = Path(docx_path)
    doc = Document(str(path))
    if comments and hasattr(doc, "add_comment"):  # python-docx >= 1.2
        _comment_activity(doc, draft, registry)
    doc.add_heading("Traceability appendix", level=1)
    rows = trace_rows(draft)
    table = doc.add_table(rows=1, cols=3)
    table.style = "Table Grid"
    for cell, h in zip(table.rows[0].cells, ["Compound No.", "Statement", "Source"]):
        cell.text = h
    for tr in rows:
        for cell, text in zip(table.add_row().cells, [_number(tr.compound_id, registry), tr.statement, tr.where()]):
            cell.text = text
    doc.save(str(path))
    return path
