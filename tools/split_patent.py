#!/usr/bin/env python3
"""split_patent.py - turn a published patent into a test package for the patent-drafting tool (task A1).

Input : a patent saved as HTML (Google Patents), plain text, or an OCR text layer; optional activity table.
Output: <out>/inputs/  what a research team would hold (SDF, activity table, synthesis notes, assay protocols)
        <out>/gold/    original claims, Markush section, summary, true mapping, QA report.
                       The gold folder is NEVER an input of the tool under test.

No chemistry is invented: structures come only from names printed in the patent (OPSIN) or from a SMILES
file supplied by the user, and every name is cross-checked against the LCMS [M+H]+ printed in the patent.
Missing / ambiguous values stay empty and are listed in gold/qa_report.json.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import random
import re
import shutil
import subprocess
import sys
import warnings
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional, Protocol

# --------------------------------------------------------------------------- text cleaning
GREEK = str.maketrans({"Α": "A", "Β": "B", "Ε": "E", "Ζ": "Z", "Η": "H", "Ι": "I", "Κ": "K",
                       "Μ": "M", "Ν": "N", "Ο": "O", "Ρ": "P", "Τ": "T", "Χ": "X"})
HEADER_RE = re.compile(r"^\s*WO\s*\d{4}/\d{5,7}(?:\s+(?:A\d|PCT/\S+))?\s*$")
MARK_RE = re.compile(r"^\s*\[(\d{4})\]\s*(.*)$")
GROUP_HEADING_RE = re.compile(r"^\s*(?:Examples?\s+[A-Z]\s*[_\-–—]\s*\w.*|EXAMPLES)\s*$")
ISO_L_RE = re.compile(r"(?<![A-Za-z])[lIΙ](?![a-z])")


def clean_text(raw: str) -> str:
    """Normalise line ends, drop running page headers (+ the page number above them), map OCR artefacts."""
    t = (raw.replace("\r\n", "\n").replace("\r", "\n").replace("\f", "\n")
         .replace("\x02", "-").replace("\xad", "-").replace("\xa0", " "))
    t = t.translate(GREEK)
    out: list[str] = []
    for line in t.split("\n"):
        if HEADER_RE.match(line):
            while out and not out[-1].strip():
                out.pop()
            if out and re.fullmatch(r"\s*\d{1,3}\s*", out[-1]):
                out.pop()
            continue
        out.append(line.rstrip())
    return "\n".join(out)


def fix_ocr_name(name: str) -> str:
    """Repair OCR errors typical for chemical names: isolated l/I -> 1 (locants), O between digits -> 0."""
    s = name.replace("\x02", "-").replace("\xad", "-")
    s = ISO_L_RE.sub("1", s)
    s = re.sub(r"(?<=\d)[Oo](?=\d)", "0", s)
    s = re.sub(r"\s+(?=[)\]])|(?<=[(\[])\s+", "", s)
    return s


def fix_name_tokens(text: str) -> tuple[str, int]:
    """Apply fix_ocr_name only to name-like tokens inside running text. Returns (text, n_fixed)."""
    n = 0

    def repl(m: re.Match) -> str:
        nonlocal n
        tok = m.group(0)
        if len(tok) >= 8 and re.search(r"[-(),\[\]]", tok) and ISO_L_RE.search(tok):
            new = fix_ocr_name(tok)
            if new != tok:
                n += 1
            return new
        return tok

    return re.sub(r"\S+", repl, text), n


def looks_like_name(text: str) -> bool:
    t = text.strip()
    if not 8 <= len(t) <= 600 or t.endswith("."):
        return False
    if re.match(r"^(LCMS|HPLC|1H|13C|Table|Example|To|The|A|An|Then|After|Method|Yield|MS)\b", t):
        return False
    if re.search(r"[=;]|\b(mg|mmol|mL|was|were|stirred|added)\b", t):
        return False
    if len(t.split()) > 4 or not re.search(r"[A-Za-z]{3,}", t):
        return False
    return bool(re.search(r"[-(),\[\]\d]", t))


def join_lines(lines: list[str]) -> str:
    out = ""
    for ln in lines:
        ln = ln.strip()
        if not ln:
            continue
        if not out:
            out = ln
        elif out.endswith("-") and not out.endswith(" -"):
            out += ln
        else:
            out += " " + ln
    return out


# --------------------------------------------------------------------------- loading
def html_to_text(html: str) -> str:
    """Flatten a Google-Patents-like HTML page to the same text layout as the OCR text ([NNNN] paragraphs)."""
    from bs4 import BeautifulSoup

    soup = BeautifulSoup(html, "lxml")
    lines: list[str] = []
    desc = soup.find(attrs={"itemprop": "description"}) or soup.body or soup
    for el in desc.find_all(["heading", "h1", "h2", "h3", "div", "p", "table"]):
        if el.name in ("heading", "h1", "h2", "h3"):
            lines.append(el.get_text(" ", strip=True))
        elif el.name == "table":
            for tr in el.find_all("tr"):
                cells = [c.get_text(" ", strip=True) for c in tr.find_all(["td", "th"])]
                lines.append(" | ".join(cells))
        elif el.get("num") and not el.find_parent("table") and not el.find_parent(attrs={"num": True}):
            lines.append(f"[{el['num']}] " + re.sub(r"\s+", " ", el.get_text(" ", strip=True)))
    claims = soup.find(attrs={"itemprop": "claims"})
    if claims is not None:
        lines += ["CLAIMS", "WHAT IS CLAIMED IS:"]
        for c in claims.find_all("div", class_=lambda c: c and "claim" in c.split() and "claim-text" not in c.split()):
            if c.find_parent("div", class_=lambda k: k and "claim" in k.split() and "claim-text" not in k.split()):
                continue
            lines.append(re.sub(r"\s+", " ", c.get_text(" ", strip=True)))
    return "\n".join(lines)


def load_patent_text(path: str | Path) -> str:
    data = Path(path).read_bytes()
    if data.startswith(b"%PDF"):
        if not shutil.which("pdftotext"):
            raise RuntimeError("pdftotext not found; save the patent as HTML/text instead")
        text = subprocess.run(["pdftotext", "-layout", str(path), "-"], capture_output=True, check=True).stdout.decode(
            "utf-8", "replace")
    else:
        text = data.decode("utf-8", errors="replace")
        if re.search(r"<\s*(html|body|section|div)\b", text[:20000], re.I):
            text = html_to_text(text)
    return clean_text(text)


# --------------------------------------------------------------------------- document model
@dataclass
class Para:
    num: Optional[str]
    lines: list[str]

    @property
    def text(self) -> str:
        return join_lines(self.lines)


@dataclass
class Document:
    lines: list[str]
    main_lines: list[str]
    paras: list[Para]
    sections: dict[str, tuple[int, int]] = field(default_factory=dict)  # name -> [start, end) in `lines`


def _find(lines: list[str], pattern: str, start: int = 0, last: bool = False) -> Optional[int]:
    rx = re.compile(pattern, re.I)
    hits = [i for i in range(start, len(lines)) if rx.match(lines[i].strip())]
    if not hits:
        return None
    return hits[-1] if last else hits[0]


def locate_sections(lines: list[str]) -> dict[str, tuple[int, int]]:
    sec: dict[str, tuple[int, int]] = {}
    n = len(lines)
    bg = _find(lines, r"BACKGROUND$")
    sm = _find(lines, r"SUMMARY$")
    if sm is not None:
        end = _find(lines, r"(INCORPORATION BY REFERENCE|DETAILED DESCRIPTION)$", sm + 1) or n
        sec["summary"] = (sm + 1, end)
    if bg is not None and sm is not None and bg < sm:
        sec["background"] = (bg + 1, sm)
    cl = _find(lines, r"CLAIMS$", last=True)
    if cl is not None:
        start = cl + 1
        if start < n and re.match(r"WHAT IS CLAIMED IS:?$", lines[start].strip(), re.I):
            start += 1
        end = _find(lines, r"INTERNATIONAL SEARCH REPORT", start) or n
        sec["claims"] = (start, end)
    mk = _find(lines, r"[A-Z]\.\s+Compounds of the disclosure$")
    if mk is not None:
        ends = [i for i in range(mk + 1, n) if re.match(r"\[\d{4}\]\s+Non-limiting examples of compounds", lines[i].strip())
                or re.match(r"[A-Z]\.\s+\S", lines[i].strip())]
        sec["markush"] = (mk + 1, ends[0] if ends else n)
    return sec


def parse_paragraphs(lines: list[str]) -> list[Para]:
    paras: list[Para] = []
    cur: Optional[Para] = None
    for ln in lines:
        if GROUP_HEADING_RE.match(ln):
            continue
        m = MARK_RE.match(ln)
        if m:
            cur = Para(m.group(1), [m.group(2)])
            paras.append(cur)
        elif ln.strip():
            if cur is None:
                cur = Para(None, [])
                paras.append(cur)
            cur.lines.append(ln)
    return paras


def parse_document(text: str) -> Document:
    lines = clean_text(text).split("\n")
    sec = locate_sections(lines)
    main = lines[: sec["claims"][0] - 1] if "claims" in sec else lines
    return Document(lines=lines, main_lines=main, paras=parse_paragraphs(main), sections=sec)


# --------------------------------------------------------------------------- examples
EX_HEAD = re.compile(r"^Example\s+(?P<label>[A-Z][0-9lIOH]{0,3})\s*[:.\-–—]\s*(?P<title>.*?)\s*:?\s*$")
SYN_ONLY = re.compile(r"^(?P<title>Synthesis of (?:Compound|Intermediate)\s+\S+?)\s*:?\s*$", re.I)
STOP_RE = re.compile(r"^It is understood that")


def fix_label(raw: str) -> str:
    m = re.fullmatch(r"([A-Z])([0-9lIOH]*)", raw)
    if not m:
        return raw
    rest = m.group(2).replace("H", "11").translate(str.maketrans({"l": "1", "I": "1", "O": "0"}))
    return m.group(1) + rest


@dataclass
class ExampleBlock:
    label_raw: Optional[str]
    label: Optional[str]
    title: str
    kind: str  # compound | intermediate | bio | method | other
    subject: Optional[str]
    heading: Para
    paras: list[Para] = field(default_factory=list)

    @property
    def residue(self) -> list[str]:
        return self.heading.lines[1:]

    @property
    def text(self) -> str:
        return "\n\n".join(p.text for p in self.paras)

    @property
    def intermediate_refs(self) -> list[str]:
        blob = " ".join(self.residue) + " " + self.text
        return sorted({m for m in re.findall(r"\bIntermediate\s+([A-Z])\b", blob) if m != self.subject})


def classify(title: str) -> tuple[str, Optional[str]]:
    m = re.search(r"Synthesis of Compound\s+(\w+)", title, re.I)
    if m:
        return "compound", m.group(1).translate(str.maketrans({"l": "1", "I": "1", "O": "0"}))
    m = re.search(r"Synthesis of Intermediate\s+([A-Za-z0-9]+)", title, re.I)
    if m:
        return "intermediate", m.group(1).upper()
    if re.search(r"assay|culture|proliferation|enzym|cell|binding|viability", title, re.I):
        return "bio", None
    if re.search(r"LCMS|method", title, re.I):
        return "method", None
    return "other", None


def split_examples(paras: list[Para]) -> list[ExampleBlock]:
    blocks: list[ExampleBlock] = []
    cur: Optional[ExampleBlock] = None
    for p in paras:
        first = p.lines[0].strip() if p.lines else ""
        m = EX_HEAD.match(first)
        if m:
            kind, subj = classify(m["title"])
            cur = ExampleBlock(m["label"], fix_label(m["label"]), m["title"], kind, subj, p)
            blocks.append(cur)
            continue
        m = SYN_ONLY.match(first)
        if m:
            kind, subj = classify(m["title"])
            cur = ExampleBlock(None, None, m["title"], kind, subj, p)
            blocks.append(cur)
            continue
        if STOP_RE.match(p.text):
            cur = None
        elif cur is not None:
            cur.paras.append(p)
    return blocks


def extract_final_name(block: ExampleBlock) -> Optional[str]:
    names = [p for p in block.paras if looks_like_name(p.text)]
    return fix_ocr_name(names[-1].text) if names else None


def extract_ms(block: ExampleBlock) -> Optional[float]:
    hits = re.findall(r"\(M\s*\+\s*H\)\s*\+?\s*=?\s*([0-9]+(?:\.[0-9]+)?)", block.text)
    return float(hits[-1]) if hits else None


# --------------------------------------------------------------------------- activity table
@dataclass
class ActivityTable:
    assays: list[str] = field(default_factory=list)
    rows: dict[str, dict[str, Optional[str]]] = field(default_factory=dict)
    bins: dict[str, tuple[float, Optional[float]]] = field(default_factory=dict)
    unit: str = ""
    headers: dict[str, str] = field(default_factory=dict)
    issues: list[dict] = field(default_factory=list)
    found: bool = False
    raw_values: bool = False  # True when values come from a user-supplied table and are passed through


def clean_assay_name(s: str) -> str:
    s = s.strip().replace("^", "-")
    s = re.sub(r"(?<=-)BMB(?=-)", "MB", s)
    s = re.sub(r"(?<=[A-Z]{2})[lI]\b", "1", s)
    return re.sub(r"\s+", " ", s).strip(" -")


def _num(s: str) -> float:
    return float(s.replace(",", ""))


def parse_legend(text: str) -> dict[str, tuple[float, Optional[float]]]:
    bins: dict[str, tuple[float, Optional[float]]] = {}
    for lo, letter, hi in re.findall(r"(\d[\d,.]*)\s*<\s*([A-Z])\s*<\s*(\d[\d,.]*)", text):
        bins[letter] = (_num(lo), _num(hi))
    for lo, letter in re.findall(r"(\d[\d,.]*)\s*<\s*([A-Z])\b(?!\s*<)", text):
        bins.setdefault(letter, (_num(lo), None))
    return bins


def class_to_interval(letter: str, bins: dict[str, tuple[float, Optional[float]]]) -> str:
    if letter not in bins:
        return letter
    lo, hi = bins[letter]
    f = lambda x: str(int(x)) if float(x).is_integer() else str(x)  # noqa: E731
    if hi is None:
        return f">{f(lo)}"
    if lo == 0:
        return f"<{f(hi)}"
    return f"{f(lo)}-{f(hi)}"


ROW_PLAIN = re.compile(r"^\s*(\d{1,3})((?:\s+[A-Z])+)\s*$")
ROW_PIPE = re.compile(r"^\s*(\d{1,3})\s*\|(.*)$")


def parse_activity(lines: list[str], single_value_column: Optional[str | int] = None) -> ActivityTable:
    t = ActivityTable()
    start = None
    for i, ln in enumerate(lines):
        if re.match(r"^\s*Table\s+\d+\s*[:.]?\s*$", ln) and any("IC50" in x for x in lines[i + 1:i + 14]):
            start = i
            break
    if start is None:
        t.issues.append({"severity": "warning", "code": "activity_table_not_found",
                         "message": "no table with IC50 header found; pass --activity"})
        return t
    t.found = True
    header: list[str] = []
    rows: list[tuple[str, str, int, bool]] = []  # (example, rest, line index, is_pipe_row)
    i = start + 1
    while i < len(lines):
        ln = lines[i]
        mp, ml = ROW_PIPE.match(ln), ROW_PLAIN.match(ln)
        if mp or ml:
            rows.append(((mp or ml).group(1), (mp or ml).group(2), i, mp is not None))
        elif rows and ln.strip() and not re.fullmatch(r"\s*\d{1,3}\s*", ln):
            break
        elif not rows and ln.strip():
            header.append(ln.strip())
        i += 1
    end = rows[-1][2] + 1 if rows else start + 1
    htxt = re.sub(r"Example\s*No\.?", "", " ".join(header))
    parts = re.split(r"IC\s*50\s*\(\s*nM\s*\)", htxt)
    t.assays = [clean_assay_name(p) for p in parts[:-1] if p.strip()]
    legend = " ".join(lines[end:end + 12])
    t.bins = parse_legend(legend)
    mu = re.search(r"IC\s*50\s*\((\w+)\)", htxt + " " + legend)
    t.unit = mu.group(1) if mu else ""
    k = max((len(r.split("|")) if pipe else len(r.split()) for _, r, _, pipe in rows), default=0)
    if not t.assays:
        t.assays = [f"assay_{j + 1}" for j in range(k)]
    for ex, rest, _, is_pipe in rows:
        if is_pipe:
            cells = [c.strip() or None for c in rest.split("|")]
            cells = [c for c in cells] + [None] * (len(t.assays) - len(cells))
            t.rows[ex] = dict(zip(t.assays, cells[: len(t.assays)]))
            continue
        classes = rest.split()
        if len(classes) == len(t.assays):
            t.rows[ex] = dict(zip(t.assays, classes))
        elif len(classes) == 1 and single_value_column is not None:
            col = t.assays[single_value_column] if isinstance(single_value_column, int) else next(
                (a for a in t.assays if str(single_value_column).lower() in a.lower()), None)
            t.rows[ex] = {a: (classes[0] if a == col else None) for a in t.assays}
            if col is None:
                t.issues.append({"severity": "error", "code": "bad_single_value_column", "example": ex,
                                 "message": f"column {single_value_column!r} not found among {t.assays}"})
        else:
            t.rows[ex] = {a: None for a in t.assays}
            t.issues.append({"severity": "warning", "code": "ambiguous_single_value", "example": ex,
                             "value": " ".join(classes),
                             "message": (f"row {ex} has {len(classes)} value(s) for {len(t.assays)} assay columns; "
                                         "the OCR text does not say which column; left empty - check the original "
                                         "table or use --single-value-column")})
    t.headers = {a: f"{a} IC50 ({t.unit})" if t.unit else f"{a} IC50" for a in t.assays}
    return t


def read_activity_override(path: str | Path) -> ActivityTable:
    import pandas as pd

    p = Path(path)
    df = pd.read_excel(p, dtype=str) if p.suffix.lower() in {".xlsx", ".xls"} else pd.read_csv(p, dtype=str)
    t = ActivityTable(found=True, raw_values=True)
    t.assays = [str(c) for c in df.columns[1:]]
    t.headers = {a: a for a in t.assays}
    for _, r in df.iterrows():
        m = re.search(r"\d+", str(r.iloc[0]))
        if m:
            t.rows[str(int(m.group(0)))] = {a: (None if str(r[a]) in ("nan", "") else str(r[a])) for a in t.assays}
    return t


# --------------------------------------------------------------------------- chemistry
class Converter(Protocol):
    def to_smiles(self, name: str) -> Optional[str]: ...


class NoConverter:
    def to_smiles(self, name: str) -> Optional[str]:
        return None


def name_candidates(name: str) -> list[str]:
    cands = [name, re.sub(r"(?<=[a-z])-(?=[a-z])", "", name), name.replace(" ", "")]
    return list(dict.fromkeys(cands))


def opsin_available() -> bool:
    try:
        import py2opsin  # noqa: F401
    except ImportError:
        return False
    return shutil.which("java") is not None


class OpsinConverter:
    """name -> SMILES with a local OPSIN (py2opsin, needs Java). Tries a few spelling repairs."""

    def __init__(self) -> None:
        self._cache: dict[str, Optional[str]] = {}

    def to_smiles(self, name: str) -> Optional[str]:
        if name in self._cache:
            return self._cache[name]
        from py2opsin import py2opsin

        res = None
        for cand in name_candidates(name):
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                out = py2opsin(cand)
            if out:
                res = out
                break
        self._cache[name] = res
        return res


def read_smiles_csv(path: str | Path) -> dict[str, str]:
    with open(path, encoding="utf-8", newline="") as f:
        return {str(int(re.search(r"\d+", r["compound"]).group(0))): r["smiles"].strip() for r in csv.DictReader(f)}


def ms_check(mol, reported: Optional[float], tol: float = 0.35) -> dict:
    from rdkit.Chem import Descriptors

    if reported is None:
        return {"reported": None, "calculated": None, "delta": None, "ok": None}
    calc = Descriptors.ExactMolWt(mol) + 1.007276
    return {"reported": reported, "calculated": round(calc, 3), "delta": round(abs(calc - reported), 3),
            "ok": abs(calc - reported) <= tol}


# --------------------------------------------------------------------------- output helpers
def slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")[:40] or "x"


def write_docx(path: Path, sections: list[tuple[str, str]]) -> None:
    import docx

    d = docx.Document()
    for head, body in sections:
        d.add_heading(head, level=1)
        for para in body.split("\n\n"):
            d.add_paragraph(para)
    d.save(str(path))


def write_txt(path: Path, sections: list[tuple[str, str]]) -> None:
    path.write_text("\n\n".join(f"{h}\n\n{b}" if h else b for h, b in sections) + "\n", encoding="utf-8")


def write_xlsx(path: Path, rows: list[list]) -> None:
    import openpyxl

    wb = openpyxl.Workbook()
    ws = wb.active
    for r in rows:
        ws.append(r)
    wb.save(str(path))


def write_csv(path: Path, rows: list[list]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


def write_sdf(path: Path, items: list[tuple[str, object]]) -> None:
    from rdkit import Chem
    from rdkit.Chem import rdDepictor

    w = Chem.SDWriter(str(path))
    for title, mol in items:
        m = Chem.Mol(mol)
        rdDepictor.Compute2DCoords(m)
        m.SetProp("_Name", title)
        w.write(m)
    w.close()


def note_text(block: ExampleBlock) -> tuple[str, int]:
    fixed = 0
    parts = []
    for p in block.paras:
        t, n = fix_name_tokens(p.text)
        fixed += n
        parts.append(t)
    return "\n\n".join(parts), fixed


def claims_text(lines: list[str]) -> str:
    claims: list[list[str]] = []
    for ln in lines:
        if not ln.strip():
            continue
        if re.match(r"^\d{1,3}\.\s", ln.strip()) or not claims:
            claims.append([ln.strip()])
        else:
            claims[-1].append(ln.strip())
    return "\n\n".join(join_lines(c) for c in claims) + "\n"


# --------------------------------------------------------------------------- main build
def build_dataset(text: str, out_dir: str | Path, *, converter: Optional[Converter] = None, messy: bool = False,
                  seed: int = 0, activity_override: Optional[str | Path] = None,
                  single_value_column: Optional[str | int] = None, assay_names: Optional[list[str]] = None,
                  smiles_override: Optional[dict[str, str]] = None, inline_intermediates: Optional[bool] = None,
                  intermediates_override: Optional[dict[str, list[str]]] = None, patent_id: str = "PATENT",
                  force: bool = False) -> dict:
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey

    out = Path(out_dir)
    if out.exists() and any(out.iterdir()):
        if not force:
            raise FileExistsError(f"{out} is not empty (use force/--force)")
        shutil.rmtree(out)
    inp, gold = out / "inputs", out / "gold"
    for d in (inp / "synthesis", inp / "bio_protocols", gold):
        d.mkdir(parents=True, exist_ok=True)
    issues: list[dict] = []
    inline = messy if inline_intermediates is None else inline_intermediates

    doc = parse_document(text)
    blocks = split_examples(doc.paras)
    inter = {b.subject: b for b in blocks if b.kind == "intermediate"}
    comp_blocks = sorted((b for b in blocks if b.kind == "compound" and (b.subject or "").isdigit()),
                         key=lambda b: int(b.subject))
    if not comp_blocks:
        issues.append({"severity": "error", "code": "no_compound_blocks",
                       "message": "no 'Synthesis of Compound N' examples found"})
    if converter is None:
        converter = OpsinConverter() if opsin_available() else NoConverter()

    # ---- compounds: names -> structures, LCMS cross-check
    comps: list[dict] = []
    ocr_fixed = 0
    for b in comp_blocks:
        n = int(b.subject)
        name = extract_final_name(b)
        smi = (smiles_override or {}).get(str(n))
        src = "smiles_csv" if smi else "opsin"
        if not smi and name:
            smi = converter.to_smiles(name)
        mol = Chem.MolFromSmiles(smi) if smi else None
        c = {"n": n, "block": b, "name": name, "mol": mol, "structure_source": src if mol else None,
             "ms": ms_check(mol, extract_ms(b)) if mol else None}
        if b.label and b.label != b.label_raw:
            issues.append({"severity": "info", "code": "ocr_label_fixed", "compound": n,
                           "message": f"example label {b.label_raw!r} read as {b.label!r}"})
        if name is None and mol is None:
            issues.append({"severity": "error", "code": "name_not_found", "compound": n,
                           "message": "no product-name paragraph found in the example"})
        elif mol is None:
            issues.append({"severity": "error", "code": "name_not_resolved", "compound": n, "name": name,
                           "message": "OPSIN could not convert the name; supply SMILES with --smiles-csv"})
        elif c["ms"]["ok"] is False:
            issues.append({"severity": "error", "code": "ms_mismatch", "compound": n, "name": name, **c["ms"],
                           "message": "structure from name does not match the LCMS [M+H]+ printed in the patent"})
        elif c["ms"]["ok"] is None:
            issues.append({"severity": "warning", "code": "ms_missing", "compound": n,
                           "message": "no LCMS [M+H]+ found, structure not cross-checked"})
        comps.append(c)
    nums = [c["n"] for c in comps]
    if len(nums) != len(set(nums)):
        issues.append({"severity": "error", "code": "duplicate_compound_numbers", "message": str(nums)})

    # ---- activity
    if activity_override:
        table = read_activity_override(activity_override)
    else:
        table = parse_activity(doc.lines, single_value_column)
    issues += [dict(i) for i in table.issues]
    if assay_names:
        if len(assay_names) != len(table.assays):
            raise ValueError(f"--assay-names needs {len(table.assays)} names")
        ren = dict(zip(table.assays, assay_names))
        table.rows = {e: {ren[a]: v for a, v in r.items()} for e, r in table.rows.items()}
        table.headers = {ren[a]: (h.replace(a, ren[a]) if not table.raw_values else ren[a])
                         for a, h in table.headers.items()}
        table.assays = assay_names
    elif table.found and not table.raw_values:
        issues.append({"severity": "info", "code": "assay_names_derived",
                       "message": f"assay names read from OCR header: {table.assays}; verify or use --assay-names"})
    for ex in table.rows:
        if int(ex) not in nums:
            issues.append({"severity": "warning", "code": "activity_row_without_compound", "example": ex})
    for n in nums:
        if table.found and str(n) not in table.rows:
            issues.append({"severity": "warning", "code": "no_activity_row", "compound": n})

    def cell(n: int, assay: str) -> str:
        v = table.rows.get(str(n), {}).get(assay)
        if v is None:
            return ""
        return v if table.raw_values else class_to_interval(v, table.bins)

    # ---- intermediates per compound
    def inter_refs(b: ExampleBlock) -> list[str]:
        refs = (intermediates_override or {}).get(b.subject, b.intermediate_refs)
        return [r for r in refs if r in inter]

    # ---- synthesis / protocol texts
    def comp_sections(c: dict, code: str) -> list[tuple[str, str]]:
        nonlocal ocr_fixed
        secs: list[tuple[str, str]] = []
        if inline:
            for r in inter_refs(c["block"]):
                t, k = note_text(inter[r])
                ocr_fixed += k
                secs.append((f"Intermediate {r}", t))
        t, k = note_text(c["block"])
        ocr_fixed += k
        secs.append((code, t))
        return secs

    rng = random.Random(seed)
    N = len(comps)
    codes: list[dict[str, Optional[str]]] = [dict() for _ in comps]
    extra: dict[int, dict] = {i: {"name_only_in": [], "sdf_index": None} for i in range(N)}
    sdf_items: list[tuple[str, object, int]] = []
    qrows = lambda assay: assay  # noqa: E731

    if not messy:
        width = max(2, len(str(max(nums, default=1))))
        for i, c in enumerate(comps):
            fn = f"synthesis/compound_{c['n']:0{width}d}.txt"
            code = f"Compound {c['n']}"
            write_txt(inp / fn, comp_sections(c, code))
            codes[i] = {fn: code, "structures.sdf": code, "activity.csv": str(c["n"])}
            if c["mol"] is not None:
                sdf_items.append((code, c["mol"], i))
        if not inline:
            for k, b in sorted(inter.items()):
                t, kk = note_text(b)
                ocr_fixed += kk
                write_txt(inp / "synthesis" / f"intermediate_{k}.txt", [(f"Intermediate {k}", t)])
        for b in blocks:
            if b.kind == "bio":
                t, kk = note_text(b)
                ocr_fixed += kk
                write_txt(inp / "bio_protocols" / f"{b.label or slug(b.title)}.txt", [(b.title, t)])
        if table.found and table.assays:
            rows = [["Example No."] + [table.headers[a] for a in table.assays]]
            for c in comps:
                rows.append([str(c["n"])] + [cell(c["n"], a) for a in table.assays])
            write_csv(inp / "activity.csv", rows)
        act_files = ["activity.csv"]
    else:
        ids = sorted(rng.sample(range(5, 300), N)) if N else []
        styles = ["Example {id}", "CPD-{id:03d}", "cmpd {id}", "ISM-{id:03d}", "Cpd.{id}"]
        rng.shuffle(styles)
        role_style = dict(zip(["sdf", "synthesis", "act0", "act1"], styles))
        code_of = lambda role, i: role_style[role].format(id=ids[i])  # noqa: E731
        named = [i for i in range(N) if comps[i]["name"]]
        name_only = set(rng.sample(named, k=min(len(named), max(1, N // 5)))) if named else set()
        name_role = {i: rng.choice(["act0", "act1"]) for i in sorted(name_only)}
        rest = [i for i in range(N) if i not in name_only and comps[i]["mol"] is not None]
        anon = set(rng.sample(rest, k=min(len(rest), N // 6))) if rest else set()

        # synthesis notes: mixed docx / txt, order shuffled
        order = list(range(N))
        rng.shuffle(order)
        half = math.ceil(N / 2)
        groups = {"synthesis/notes_1.docx": sorted(order[:half], key=lambda i: ids[i]),
                  "synthesis/notes_2.txt": sorted(order[half:], key=lambda i: ids[i])}
        for fn, idxs in groups.items():
            if not idxs:
                continue
            secs: list[tuple[str, str]] = []
            for i in idxs:
                secs += comp_sections(comps[i], code_of("synthesis", i))
                codes[i][fn] = code_of("synthesis", i)
            (write_docx if fn.endswith(".docx") else write_txt)(inp / fn, secs)
        if not inline:
            for k, b in sorted(inter.items()):
                t, kk = note_text(b)
                ocr_fixed += kk
                write_txt(inp / "synthesis" / f"intermediate_{k}.txt", [(f"Intermediate {k}", t)])
        meth = [b for b in blocks if b.kind == "method"]
        if meth:
            write_txt(inp / "synthesis" / "general_methods.txt", [(b.title, note_text(b)[0]) for b in meth])
        for j, b in enumerate(x for x in blocks if x.kind == "bio"):
            t, kk = note_text(b)
            ocr_fixed += kk
            ext = "docx" if j % 2 == 0 else "txt"
            (write_docx if ext == "docx" else write_txt)(inp / "bio_protocols" / f"{slug(b.title)}.{ext}", [(b.title, t)])

        # split activity tables: assay k -> file k (xlsx with 2 header rows / csv)
        act_files = []
        if table.found:
            for a_idx, assay in enumerate(table.assays):
                role = f"act{a_idx % 2}"
                ext = "xlsx" if a_idx % 2 == 0 else "csv"
                fn = f"activity_{slug(assay)}.{ext}"
                act_files.append(fn)
                body = [["Compound", table.headers[assay]]]
                for i in sorted(range(N), key=lambda i: ids[i]):
                    use_name = i in name_only and name_role[i] == role
                    body.append([comps[i]["name"] if use_name else code_of(role, i), cell(comps[i]["n"], assay)])
                    if use_name:
                        if fn not in extra[i]["name_only_in"]:
                            extra[i]["name_only_in"].append(fn)
                    else:
                        codes[i][fn] = code_of(role, i)
                if ext == "xlsx":
                    write_xlsx(inp / fn, [[f"{assay} results"], *body])
                else:
                    write_csv(inp / fn, body)
        # SDF: order shuffled, some records anonymous
        sdf_order = [i for i in range(N) if comps[i]["mol"] is not None]
        rng.shuffle(sdf_order)
        for i in sdf_order:
            title = "" if i in anon else code_of("sdf", i)
            sdf_items.append((title, comps[i]["mol"], i))
            codes[i]["structures.sdf"] = title or None
        for i in range(N):
            codes[i]["internal_id"] = ids[i]  # type: ignore[assignment]

    write_sdf(inp / "structures.sdf", [(t, m) for t, m, _ in sdf_items])
    for pos, (_, _, i) in enumerate(sdf_items):
        extra[i]["sdf_index"] = pos

    # ---- gold
    def sec_text(name: str) -> str:
        if name not in doc.sections:
            issues.append({"severity": "warning", "code": "section_not_found", "section": name})
            return ""
        a, b = doc.sections[name]
        return "\n".join(ln for ln in doc.lines[a:b] if ln.strip()) + "\n"

    (gold / "claims.txt").write_text(claims_text(doc.lines[slice(*doc.sections["claims"])]) if "claims" in doc.sections
                                     else sec_text("claims"), encoding="utf-8")
    (gold / "summary.txt").write_text(sec_text("summary"), encoding="utf-8")
    (gold / "markush.txt").write_text(sec_text("markush"), encoding="utf-8")
    if "background" in doc.sections:
        (gold / "background.txt").write_text(sec_text("background"), encoding="utf-8")

    mapping_compounds = []
    flat: dict[str, int] = {}
    for i, c in enumerate(comps):
        cd = {k: v for k, v in codes[i].items() if k != "internal_id"}
        for v in cd.values():
            if v:
                flat[str(v)] = c["n"]
        mol = c["mol"]
        mapping_compounds.append({
            "patent_number": c["n"], "example_label": c["block"].label, "example_label_raw": c["block"].label_raw,
            "internal_id": codes[i].get("internal_id"), "name": c["name"],
            "smiles": Chem.MolToSmiles(mol) if mol is not None else None,
            "inchikey": MolToInchiKey(mol) if mol is not None else None,
            "structure_source": c["structure_source"], "ms_check": c["ms"],
            "codes": cd, "name_only_in": extra[i]["name_only_in"], "sdf_index": extra[i]["sdf_index"],
            "intermediates": inter_refs(c["block"]),
            "source_paragraphs": [p.num for p in [c["block"].heading] + c["block"].paras if p.num],
        })
    (gold / "mapping.json").write_text(json.dumps({
        "patent_id": patent_id, "mode": "messy" if messy else "clean", "seed": seed if messy else None,
        "n_compounds": len(comps), "compounds": mapping_compounds, "code_to_patent_number": flat,
        "note": "patent_number = order of 'Synthesis of Compound N' in the patent; activity 'Example No.' is "
                "assumed equal to the compound number (Table 2 caption refers to Table 1 compounds)."},
        indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    (gold / "activity_classes.json").write_text(json.dumps({
        "assays": table.assays, "unit": table.unit,
        "bins": {k: list(v) for k, v in table.bins.items()}, "classes": table.rows,
        "note": "The patent publishes classes (A-D), not numeric IC50. inputs/ carries the class intervals as "
                "qualifier strings ('<50', '50-1000', '>10000'). Empty = not published / ambiguous."},
        indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    n_struct = len(sdf_items)
    report = {"patent_id": patent_id, "n_compounds": len(comps), "n_structures": n_struct,
              "n_ms_ok": sum(1 for c in comps if c["ms"] and c["ms"]["ok"]), "ocr_name_tokens_fixed": ocr_fixed,
              "issues": sorted(issues, key=lambda x: (x["severity"] != "error", x["code"], str(x.get("compound", x.get("example", ""))))),
              "activity_files": act_files if table.found else []}
    (gold / "qa_report.json").write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return report


# --------------------------------------------------------------------------- CLI
def main(argv: Optional[list[str]] = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--patent", required=True, help="patent as .html / .txt (Google Patents or OCR text) / .pdf")
    ap.add_argument("--out", required=True, help="output folder (inputs/ + gold/)")
    ap.add_argument("--activity", help="optional activity table (csv/xlsx), first column = example number")
    ap.add_argument("--smiles-csv", help="optional csv with columns compound,smiles (overrides OPSIN)")
    ap.add_argument("--messy", action="store_true", help="perturb the package deterministically (codes, formats)")
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--patent-id", default=None)
    ap.add_argument("--single-value-column", help="assay column for table rows that carry only one value")
    ap.add_argument("--assay-names", help="comma-separated assay names overriding the OCR header")
    ap.add_argument("--intermediates-json", help='json {"1": ["A","B"]} overriding detected intermediates')
    ap.add_argument("--inline-intermediates", dest="inline", action="store_true", default=None)
    ap.add_argument("--no-inline-intermediates", dest="inline", action="store_false")
    ap.add_argument("--no-opsin", action="store_true", help="do not use OPSIN (use with --smiles-csv)")
    ap.add_argument("--force", action="store_true", help="overwrite a non-empty output folder")
    a = ap.parse_args(argv)

    text = load_patent_text(a.patent)
    svc: Optional[int | str] = a.single_value_column
    if isinstance(svc, str) and svc.isdigit():
        svc = int(svc) - 1
    try:
        rep = build_dataset(
            text, a.out, converter=NoConverter() if a.no_opsin else None, messy=a.messy, seed=a.seed,
            activity_override=a.activity, single_value_column=svc,
            assay_names=[s.strip() for s in a.assay_names.split(",")] if a.assay_names else None,
            smiles_override=read_smiles_csv(a.smiles_csv) if a.smiles_csv else None, inline_intermediates=a.inline,
            intermediates_override=json.loads(Path(a.intermediates_json).read_text()) if a.intermediates_json else None,
            patent_id=a.patent_id or Path(a.patent).stem, force=a.force)
    except FileExistsError as e:
        print(f"error: {e}", file=sys.stderr)
        return 2
    sev = {s: sum(1 for i in rep["issues"] if i["severity"] == s) for s in ("error", "warning", "info")}
    print(f"compounds: {rep['n_compounds']}  structures: {rep['n_structures']}  LCMS-confirmed: {rep['n_ms_ok']}  "
          f"issues: {sev}  -> {a.out}/gold/qa_report.json")
    return 0 if rep["n_compounds"] else 1


if __name__ == "__main__":
    sys.exit(main())
