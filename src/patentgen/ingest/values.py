"""Parsing of one measurement cell: '>10 uM', '12 +- 3', '50-1000', 'ND', '0,5' ... (no guessing).

Anything that is not understood is returned as kind='unparsed' with the raw text; callers keep the raw text and
raise a warning instead of inventing a number.
"""
from __future__ import annotations

import re
from dataclasses import dataclass
from typing import Iterable, Optional

UNIT_MAP = {"nm": "nM", "um": "uM", "µm": "uM", "μm": "uM", "mm": "mM", "pm": "pM", "fm": "fM", "m": "M", "%": "%",
            "нм": "nM", "мкм": "uM", "мм": "mM", "пм": "pM"}

_NUM = r"\d+(?:[.,]\d+)*(?:[eE][+-]?\d+)?"
_VALUE_RE = re.compile(
    rf"^(?P<op><=|>=|≤|≥|<|>|=|~|≈)?\s*(?P<a>{_NUM})"
    rf"(?:\s*(?:\+-|\+/-|±)\s*(?P<sd>{_NUM}))?"
    rf"(?:\s*[-–—]\s*(?P<b>{_NUM}))?"
    r"\s*(?P<unit>[A-Za-zµμ%а-яА-Я]+)?"
    r"\s*(?:\(\s*n\s*=\s*(?P<n>\d+)\s*\))?$")
_ND_RE = re.compile(r"^(?:n\.?/?d\.?|n\.?/?t\.?|n\.?/?a\.?|not\s+(?:determined|tested|available|measured)|[—–\-]+)$",
                    re.I)
_THOUSANDS_RE = re.compile(r"^\d{1,3}(?:,\d{3})+(?:\.\d+)?$")
_DECIMAL_COMMA_RE = re.compile(r"^\d+,(?:\d{1,2}|\d{4,})$")


@dataclass(frozen=True)
class ParsedValue:
    kind: str  # value | nd | class | blank | unparsed
    raw: str
    relation: str = "="
    value: Optional[float] = None
    value_max: Optional[float] = None
    unit: Optional[str] = None
    n_replicates: Optional[int] = None
    notes: tuple[str, ...] = ()


def normalize_unit(u: Optional[str]) -> Optional[str]:
    return UNIT_MAP.get(u.lower()) if u else None


def detect_decimal_comma(cells: Iterable[str]) -> bool:
    """True if the table writes decimals with a comma ('0,5', '3,25') rather than thousands ('1,000')."""
    return any(_DECIMAL_COMMA_RE.match(str(c).strip()) for c in cells if c is not None)


def _to_float(s: str, decimal_comma: bool) -> float:
    if "," not in s:
        return float(s)
    if decimal_comma:
        return float(s.replace(".", "").replace(",", ".")) if "." in s and s.rfind(",") > s.rfind(".") \
            else float(s.replace(",", "."))
    if _THOUSANDS_RE.match(s):
        return float(s.replace(",", ""))
    raise ValueError(s)


def parse_value(cell: object, default_unit: Optional[str] = None, decimal_comma: bool = False) -> ParsedValue:
    raw = "" if cell is None else str(cell).strip()
    if not raw:
        return ParsedValue("blank", raw)
    if _ND_RE.match(raw):
        return ParsedValue("nd", raw)
    if re.fullmatch(r"[A-Z]", raw):
        return ParsedValue("class", raw)
    m = _VALUE_RE.match(raw)
    if not m:
        return ParsedValue("unparsed", raw)
    unit = normalize_unit(m["unit"]) if m["unit"] else default_unit
    if m["unit"] and unit is None:
        return ParsedValue("unparsed", raw)
    try:
        a = _to_float(m["a"], decimal_comma)
        b = _to_float(m["b"], decimal_comma) if m["b"] else None
    except ValueError:
        return ParsedValue("unparsed", raw)
    notes: list[str] = []
    op = m["op"]
    if b is not None:
        if op not in (None, "=") or m["sd"] or a > b:
            return ParsedValue("unparsed", raw)
        rel, vmax = "range", b
    else:
        vmax = None
        rel = {"<": "<", ">": ">", "=": "=", None: "="}.get(op)
        if op in ("<=", "≤"):
            rel = "<"
            notes.append("le_approximated")
        elif op in (">=", "≥"):
            rel = ">"
            notes.append("ge_approximated")
        elif op in ("~", "≈"):
            rel = "="
            notes.append("approximate")
    if m["sd"]:
        notes.append("sd_dropped")
    return ParsedValue("value", raw, rel, a, vmax, unit, int(m["n"]) if m["n"] else None, tuple(notes))
