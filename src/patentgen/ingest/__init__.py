"""patentgen.ingest - read the research team's files (SDF, tables, free text) into models.

    result = ingest_folder("inputs/", llm=client)   # llm optional; without it nothing is extracted from free text
    draft = result.to_draft()

Compound references in tables/texts are kept exactly as written (`compound_ref`); matching them to structures is the
registry's job (A3).
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from patentgen.ingest.sdf import SdfRecord, read_sdf
from patentgen.ingest.sdf import assay_results as sdf_assay_results
from patentgen.ingest.tables import TableReport, read_table_file
from patentgen.ingest.text import classify_text, read_text_file
from patentgen.models import (AssayProtocol, AssayResult, Compound, PatentDraft, SynthesisRecord,
                              ValidationIssue)

__all__ = ["IngestResult", "ingest_folder", "read_sdf", "read_table_file", "read_text_file", "classify_text",
           "SdfRecord", "TableReport"]

SYN_DIRS = {"synthesis", "syntheses", "chemistry"}
PROTO_DIRS = {"bio_protocols", "protocols", "bio", "biology"}
TABLE_EXT = {".csv", ".tsv", ".xlsx", ".xlsm"}
TEXT_EXT = {".txt", ".docx", ".md", ".pdf"}


@dataclass
class IngestResult:
    compounds: list[Compound] = field(default_factory=list)
    sdf_records: list[SdfRecord] = field(default_factory=list)
    syntheses: list[SynthesisRecord] = field(default_factory=list)
    protocols: list[AssayProtocol] = field(default_factory=list)
    results: list[AssayResult] = field(default_factory=list)
    issues: list[ValidationIssue] = field(default_factory=list)
    tables: list[TableReport] = field(default_factory=list)
    files: dict[str, str] = field(default_factory=dict)  # relative path -> sdf | table | synthesis | protocol | skipped

    def to_draft(self) -> PatentDraft:
        return PatentDraft(compounds=self.compounds, syntheses=self.syntheses, protocols=self.protocols,
                           results=self.results, issues=self.issues)


def _text_kind(path: Path, root: Path) -> Optional[str]:
    parents = {p.lower() for p in path.relative_to(root).parts[:-1]}
    if parents & SYN_DIRS:
        return "synthesis"
    if parents & PROTO_DIRS:
        return "protocol"
    return None  # decided from the content


def ingest_folder(root: str | Path, *, llm: Any = None) -> IngestResult:
    """Ingest every supported file under `root`. A folder named 'gold' is never read."""
    root = Path(root)
    res = IngestResult()
    for path in sorted(p for p in root.rglob("*") if p.is_file()):
        rel = path.relative_to(root).as_posix()
        parts = [p.lower() for p in path.relative_to(root).parts[:-1]]
        if "gold" in parts:
            if not any(i.code == "gold_folder_skipped" for i in res.issues):
                res.issues.append(ValidationIssue(
                    severity="warning", code="gold_folder_skipped",
                    message="a 'gold' folder was found and skipped: the answer key is never an input", refs=[]))
            continue
        if path.name.startswith(".") or "__pycache__" in parts:
            continue
        ext = path.suffix.lower()
        if ext == ".sdf":
            recs, iss = read_sdf(path, root=root)
            res.sdf_records += recs
            res.compounds += [r.compound for r in recs]
            res.issues += iss
            ar, iss = sdf_assay_results(recs)
            res.results += ar
            res.issues += iss
            res.files[rel] = "sdf"
        elif ext in TABLE_EXT:
            r, iss, reps = read_table_file(path, root=root, llm=llm)
            res.results += r
            res.issues += iss
            res.tables += reps
            res.files[rel] = "table"
        elif ext in TEXT_EXT:
            kind = _text_kind(path, root)
            syn, prot, iss = read_text_file(path, kind=kind, root=root, llm=llm)
            res.syntheses += syn
            res.protocols += prot
            res.issues += iss
            res.files[rel] = kind or ("synthesis" if syn else "protocol" if prot else "skipped")
        else:
            res.files[rel] = "skipped"
            res.issues.append(ValidationIssue(severity="info", code="file_skipped",
                                              message=f"{rel}: unsupported file type", refs=[rel]))
    return res
