"""Free-text ingest (docx / txt / md / pdf) -> SynthesisRecord / AssayProtocol.

Splitting into per-compound blocks is deterministic (headings). The record `text` is the verbatim block text and the
compound reference is the heading copied exactly (never normalised - that is the registry's job, A3). The LLM only
extracts yield and analytics into strict JSON, and EVERY value it returns is verified against the block text before
it is kept (a yield must appear as 'N%', an analytics string must be a substring, a unit must occur in the text).
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import zipfile
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from patentgen.ingest.values import normalize_unit
from patentgen.models import AssayProtocol, Source, SynthesisRecord, ValidationIssue

DEFAULT_HEADER_RE = re.compile(
    r"(?:(?:intermediate|compound|cmpd|cpd|example|ex|ism|соединение|пример|промежуточное\s+соединение|интермедиат)"
    r"[\s.\-_#:№]*(?:[A-Za-zА-Яа-я]|[\w\-.]*\d[\w\-.]*)|[A-Za-z]{2,6}[-_ ]?\d{1,5}|\d{1,4})", re.I)
INTERMEDIATE_RE = re.compile(r"^(?:intermediate|промежуточное|интермедиат)", re.I)

SYN_SYSTEM = ("You extract structured data from chemistry lab notes. Return only JSON matching the schema. Copy "
              "compound references exactly as written. If a value is not stated, use null. Never infer, correct or "
              "normalize chemical names, yields or spectra.")
SYN_SCHEMA = {
    "type": "object",
    "properties": {"compound_ref": {"type": ["string", "null"]}, "yield_pct": {"type": ["number", "null"]},
                   "analytics": {"type": "object", "additionalProperties": {"type": "string"}}},
    "required": ["compound_ref", "yield_pct", "analytics"], "additionalProperties": False}
PROTO_SYSTEM = ("You extract structured data from biological assay protocols. Return only JSON matching the schema. "
                "If a value is not stated, use null. Never infer, correct or normalize names or units.")
PROTO_SCHEMA = {
    "type": "object",
    "properties": {"name": {"type": ["string", "null"]}, "units": {"type": ["string", "null"]}},
    "required": ["name", "units"], "additionalProperties": False}

_SYN_KW = re.compile(r"LC-?MS|NMR|\byield|stirred|extracted|concentrated|chromatograph|\[M\+H\]|\(M\+H\)|выход|"
                     r"перемешива|экстраги|упарил|колоночн", re.I)
_ASSAY_KW = re.compile(r"\bassay|incubat|IC50|\bcells?\b|buffer|\bplates?\b|substrate|enzyme|протокол|клетк|инкубир|"
                       r"фермент|буфер|luminescen|fluoresc", re.I)


def classify_text(text: str) -> str:
    s, a = len(_SYN_KW.findall(text)), len(_ASSAY_KW.findall(text))
    if s >= 2 and s >= a:
        return "synthesis"
    if a >= 2 and a > s:
        return "protocol"
    return "unknown"


# ------------------------------------------------------------------ reading
@dataclass
class _Par:
    text: str
    heading: bool
    first: int  # paragraph number (docx) or first line (txt)
    last: int


def read_paragraphs(path: Path) -> tuple[list[_Par], str]:
    ext = path.suffix.lower()
    if ext == ".docx" and zipfile.is_zipfile(path):
        import docx

        pars, n = [], 0
        for p in docx.Document(str(path)).paragraphs:
            if not p.text.strip():
                continue
            n += 1
            style = (p.style.name or "") if p.style is not None else ""
            pars.append(_Par(p.text.strip(), style.startswith(("Heading", "Title")), n, n))
        return pars, "docx"
    if ext == ".pdf":
        if not shutil.which("pdftotext"):
            raise RuntimeError("pdftotext is not installed")
        text = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, check=True
                              ).stdout.decode("utf-8", "replace").replace("\f", "\n")
    else:
        text = path.read_text(encoding="utf-8-sig", errors="replace")
    pars: list[_Par] = []
    buf: list[str] = []
    start = 0
    lines = text.replace("\r\n", "\n").split("\n")
    for i, ln in enumerate(lines + [""], 1):
        if ln.strip():
            if not buf:
                start = i
            buf.append(ln.rstrip())
        elif buf:
            body = "\n".join(buf)
            md = ext == ".md" and len(buf) == 1 and body.lstrip().startswith("#")
            pars.append(_Par(body.lstrip("# ").strip() if md else body, md, start, i - 1))
            buf = []
    return pars, "txt"


@dataclass
class _Block:
    heading: Optional[str]
    pars: list[_Par] = field(default_factory=list)
    head_par: Optional[_Par] = None

    @property
    def text(self) -> str:
        return "\n\n".join(p.text for p in self.pars)

    def location(self, fmt: str) -> str:
        ps = ([self.head_par] if self.head_par else []) + self.pars
        a, b = ps[0].first, ps[-1].last
        return f"paragraph {a}" if fmt == "docx" and a == b else (
            f"paragraphs {a}-{b}" if fmt == "docx" else f"lines {a}-{b}")


def split_blocks(pars: list[_Par], is_heading) -> tuple[list[_Block], list[_Par]]:
    """-> (blocks, preamble paragraphs before the first heading)."""
    blocks: list[_Block] = []
    pre: list[_Par] = []
    cur: Optional[_Block] = None
    for p in pars:
        if is_heading(p):
            cur = _Block(p.text.strip(), [], p)
            blocks.append(cur)
        elif cur is None:
            pre.append(p)
        else:
            cur.pars.append(p)
    if not blocks and pre:
        return [_Block(None, pre, None)], []
    return blocks, pre


# ------------------------------------------------------------------ verification helpers
def _squash(s: str) -> str:
    return re.sub(r"\s+", "", s).lower()


def _percent_numbers(text: str) -> list[float]:
    return [float(x.replace(",", ".")) for x in re.findall(r"(\d+(?:[.,]\d+)?)\s*%", text)]


_MH_RE = re.compile(r"[\[(]M\s*\+\s*H[\])][+⁺]?\s*[=:]?\s*(\d+(?:[.,]\d+)?)")


def _det_analytics(text: str) -> dict[str, Any]:
    mh = [float(x.replace(",", ".")) for x in _MH_RE.findall(text)]
    return {"mh": mh} if mh else {}


def _key(k: str) -> str:
    return re.sub(r"\W+", "_", k.lower()).strip("_") or "value"


def _call(llm: Any, prompt: str, schema: dict, system: str, rel: str, loc: str,
          issues: list[ValidationIssue]) -> Optional[dict]:
    try:
        return llm.complete_json(prompt, schema, system=system)
    except Exception as e:  # invalid JSON after retries, provider error ...
        issues.append(ValidationIssue(severity="warning", code="llm_extraction_failed",
                                      message=f"{rel}: {loc}: LLM extraction failed ({type(e).__name__}); "
                                              "the record keeps its text but no extracted fields",
                                      refs=[f"{rel}:{loc}"]))
        return None


# ------------------------------------------------------------------ main
def read_text_file(path: str | Path, *, kind: Optional[str] = None, root: Optional[str | Path] = None,
                   llm: Any = None, header_re: Optional[re.Pattern] = None,
                   ) -> tuple[list[SynthesisRecord], list[AssayProtocol], list[ValidationIssue]]:
    path = Path(path)
    rel = path.relative_to(root).as_posix() if root else path.name
    issues: list[ValidationIssue] = []
    try:
        pars, fmt = read_paragraphs(path)
    except Exception as e:
        return [], [], [ValidationIssue(severity="error", code="text_unreadable",
                                        message=f"{rel}: {type(e).__name__}: {e}", refs=[rel])]
    if path.suffix.lower() == ".docx" and fmt == "txt":
        issues.append(ValidationIssue(severity="info", code="docx_is_plain_text",
                                      message=f"{rel}: .docx extension but not a Word file; read as plain text",
                                      refs=[rel]))
    if kind is None:
        kind = classify_text("\n".join(p.text for p in pars))
        if kind == "unknown":
            return [], [], [ValidationIssue(severity="warning", code="text_kind_unknown",
                                            message=f"{rel}: cannot tell synthesis notes from an assay protocol; "
                                                    "put the file into synthesis/ or bio_protocols/",
                                            refs=[rel])]
    if kind == "synthesis":
        return _synthesis(pars, fmt, rel, llm, header_re or DEFAULT_HEADER_RE, issues, path.stem), [], issues
    return [], _protocols(pars, fmt, rel, path, llm, issues), issues


_STAGE_RE = re.compile(r"^(?:stage|step|стадия|этап)\b", re.I)


def _file_is_one_compound(stem: str, blocks: list[_Block], header_re) -> bool:
    """True for 'ISM0247.docx': the file name is the compound code and its headings are synthesis stages.
    The whole file is then ONE compound (one Example with several steps), not one compound per stage."""
    if not stem or header_re.fullmatch(stem.strip()) is None:
        return False
    return any(b.heading and _STAGE_RE.match(b.heading.strip()) for b in blocks)


def _synthesis(pars, fmt, rel, llm, header_re, issues, stem: str = "") -> list[SynthesisRecord]:
    def is_heading(p: _Par) -> bool:
        return p.heading or ("\n" not in p.text and len(p.text) <= 40 and header_re.fullmatch(p.text.strip()) is not None)

    blocks, pre = split_blocks(pars, is_heading)
    if _file_is_one_compound(stem, blocks, header_re):
        # the first line is the file's own code (it becomes the reference); internal codes stay out of the text
        text = "\n\n".join(p.text for p in pars if p.text.strip() and p.text.strip() != stem.strip())
        if not text.strip():
            return []
        first, last = pars[0].first, pars[-1].last
        blocks = [_Block(stem, [_Par(text=text, heading=False, first=first, last=last)])]
        pre = []
    if pre:
        issues.append(ValidationIssue(severity="info", code="text_before_first_heading",
                                      message=f"{rel}: {len(pre)} paragraph(s) before the first compound heading "
                                              "were not attributed to any compound", refs=[rel]))
    out: list[SynthesisRecord] = []
    for b in blocks:
        if not b.pars:
            issues.append(ValidationIssue(severity="warning", code="empty_block",
                                          message=f"{rel}: heading {b.heading!r} has no text", refs=[rel]))
            continue
        text, loc = b.text, b.location(fmt)
        ref = b.heading
        data: Optional[dict] = None
        if llm is not None:
            data = _call(llm, f"Schema: {json.dumps(SYN_SCHEMA)}. Text: {text}", SYN_SCHEMA, SYN_SYSTEM, rel, loc, issues)
        if ref is None and data and data.get("compound_ref") and data["compound_ref"] in text:
            ref = data["compound_ref"]
        if ref is None:
            issues.append(ValidationIssue(severity="warning", code="block_without_compound_ref",
                                          message=f"{rel}: {loc}: no compound heading and no verifiable reference in "
                                                  "the text; block not imported", refs=[f"{rel}:{loc}"]))
            continue
        analytics: dict[str, Any] = {}
        y: Optional[float] = None
        if data:
            y = data.get("yield_pct")
            if y is not None:
                if not 0 <= y <= 100:
                    issues.append(ValidationIssue(severity="warning", code="yield_out_of_range",
                                                  message=f"{rel}: {loc}: yield {y}% dropped (outside 0-100)",
                                                  refs=[f"{rel}:{loc}"]))
                    y = None
                elif not any(abs(y - v) < 1e-9 for v in _percent_numbers(text)):
                    issues.append(ValidationIssue(severity="warning", code="yield_not_verified",
                                                  message=f"{rel}: {loc}: yield {y}% proposed by the LLM does not "
                                                          "occur in the text; dropped", refs=[f"{rel}:{loc}"]))
                    y = None
            dropped = []
            for k, v in (data.get("analytics") or {}).items():
                if isinstance(v, str) and v.strip() and _squash(v) in _squash(text):
                    analytics[_key(k)] = v
                else:
                    dropped.append(k)
            if dropped:
                issues.append(ValidationIssue(severity="warning", code="analytics_not_verified",
                                              message=f"{rel}: {loc}: analytics {dropped} not found in the text; "
                                                      "dropped", refs=[f"{rel}:{loc}"]))
        analytics.update(_det_analytics(text))
        if INTERMEDIATE_RE.match(ref):
            analytics["block_kind"] = "intermediate"
        out.append(SynthesisRecord(compound_ref=ref, text=text, yield_pct=y, analytics=analytics,
                                   source=Source(file=rel, location=loc)))
    return out


def _protocols(pars, fmt, rel, path, llm, issues) -> list[AssayProtocol]:
    def is_title(p: _Par) -> bool:
        t = p.text.strip()
        return p.heading or ("\n" not in t and len(t) <= 80 and not t.endswith((".", ":", ";", ",")) and
                             len(t.split()) <= 10 and t[:1].isupper())

    # a heading = docx heading style, or a short title-like line followed by more text
    flags = {id(p): p.heading or (is_title(p) and (i == 0 or len(p.text.split()) <= 6) and i + 1 < len(pars))
             for i, p in enumerate(pars)}
    blocks, _ = split_blocks(pars, lambda p: flags[id(p)])
    out: list[AssayProtocol] = []
    stem = path.stem
    for b in blocks:
        if not b.pars:
            continue
        text, loc = b.text, b.location(fmt)
        name = b.heading or stem.replace("_", " ").strip().title()
        units: Optional[str] = None
        if llm is not None:
            data = _call(llm, f"Schema: {json.dumps(PROTO_SCHEMA)}. Text: {text}", PROTO_SCHEMA, PROTO_SYSTEM,
                         rel, loc, issues)
            if data and data.get("units"):
                u = data["units"].strip()
                if re.search(rf"(?<![A-Za-z]){re.escape(u)}(?![A-Za-z])", text) and normalize_unit(u):
                    units = u
                else:
                    issues.append(ValidationIssue(severity="warning", code="units_not_verified",
                                                  message=f"{rel}: {loc}: units {u!r} proposed by the LLM are not "
                                                          "in the text; dropped", refs=[f"{rel}:{loc}"]))
        sid = re.sub(r"[^\w]+", "_", stem.lower(), flags=re.U).strip("_")
        hid = re.sub(r"[^\w]+", "_", name.lower(), flags=re.U).strip("_")
        pid = sid if hid == sid or not b.heading else f"{sid}_{hid}"
        out.append(AssayProtocol(id=pid, name=name, text=text, units=units, source=Source(file=rel, location=loc)))
    ids_seen = [p.id for p in out]
    if len(ids_seen) != len(set(ids_seen)):
        issues.append(ValidationIssue(severity="warning", code="duplicate_protocol_id",
                                      message=f"{rel}: several protocols got the same id", refs=[rel]))
    return out
