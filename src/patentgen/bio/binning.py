"""Numeric assay results -> activity categories chosen by the user (A, B, C ...). Deterministic, no LLM, no guessing.

Semantics
- Bins are half-open on the real line: min <= value < max (min/max None = open). 'Exactly 100 nM' belongs to the bin
  that starts at 100.
- Every result is turned into an interval in nM: '=' -> a point, '<X' -> (-inf, X), '>X' -> (X, +inf),
  range -> [a, b]. A qualifier/range gets a category only if the WHOLE interval lies inside one bin ('>X' with X at or
  above the lower bound of the open top bin -> that bin); otherwise it is 'unclassified' with a warning.
- Replicates ('=' results of one compound/assay) are aggregated (geometric mean by default, as for IC50/Ki) and n is kept.
- A missing unit is never assumed (pass default_unit explicitly); ND is 'no data', not a category.
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, field
from statistics import mean, median
from typing import Any, Iterable, Mapping, Optional

import pandas as pd

from patentgen.bio.units import to_nM
from patentgen.models import ActivityBin, AssayResult, ValidationIssue

UNCLASSIFIED = "unclassified"
FIELDS = ["category", "value_nM", "raw", "n", "warning"]
INF = math.inf


def _r(x: float) -> float:
    """12 significant digits: removes float noise so that e.g. geomean(10, 1000) is exactly 100."""
    return float(f"{x:.12g}")


@dataclass(frozen=True)
class _Bin:
    label: str
    lo: float
    hi: float


@dataclass
class Cell:
    category: Optional[str]  # bin label | 'unclassified' | None (no data)
    status: str  # classified | unclassified | nd
    value_nM: Optional[float] = None
    raw: str = ""
    n: int = 0
    warnings: list[str] = field(default_factory=list)


@dataclass
class BinningResult:
    table: pd.DataFrame
    cells: dict[tuple[str, str], Cell]
    issues: list[ValidationIssue]

    def category(self, compound: str, assay: str) -> Optional[str]:
        c = self.cells.get((compound, assay))
        return c.category if c else None


# ------------------------------------------------------------------ bins
def _prepare_bins(bins: Iterable[ActivityBin], issues: list[ValidationIssue]) -> dict[str, list[_Bin]]:
    by: dict[str, list[ActivityBin]] = {}
    for b in bins:
        by.setdefault(b.assay_id, []).append(b)
    out: dict[str, list[_Bin]] = {}
    for assay, bs in by.items():
        labels = [b.label for b in bs]
        if len(set(labels)) != len(labels):
            raise ValueError(f"assay {assay!r}: duplicate bin labels {labels}")
        conv: list[_Bin] = []
        for b in bs:
            lo = -INF if b.min is None else to_nM(b.min, b.unit)
            hi = INF if b.max is None else to_nM(b.max, b.unit)
            if lo is None or hi is None:
                raise ValueError(f"assay {assay!r}: bin {b.label!r} has an unknown unit {b.unit!r}")
            conv.append(_Bin(b.label, -INF if lo == -INF else _r(lo), INF if hi == INF else _r(hi)))
        conv.sort(key=lambda x: (x.lo, x.hi))
        for a, c in zip(conv, conv[1:]):
            if a.hi > c.lo:
                raise ValueError(f"assay {assay!r}: bins {a.label!r} and {c.label!r} overlap")
            if a.hi < c.lo:
                issues.append(ValidationIssue(
                    severity="warning", code="bins_gap", refs=[assay],
                    message=f"assay {assay!r}: values between {a.label!r} (<{a.hi:g} nM) and {c.label!r} "
                            f"(>={c.lo:g} nM) belong to no category"))
        out[assay] = conv
    return out


def _classify(lo: float, hi: float, point: bool, bins: list[_Bin]) -> Optional[str]:
    if point:
        return next((b.label for b in bins if b.lo <= lo < b.hi), None)
    inside = [b.label for b in bins if lo >= b.lo and hi <= b.hi]
    return inside[0] if len(inside) == 1 else None


# ------------------------------------------------------------------ main
def bin_results(results: Iterable[AssayResult], bins: Iterable[ActivityBin], *, key: str = "compound_id",
                aggregate: str | Mapping[str, str] = "geomean", default_unit: Optional[str] = None) -> BinningResult:
    """Classify results per (compound, assay). `key`: 'compound_id' (falls back to compound_ref with a warning)
    or 'compound_ref'. `aggregate`: 'geomean' | 'mean' | 'median' (one for all assays or per assay_id)."""
    issues: list[ValidationIssue] = []
    bmap = _prepare_bins(bins, issues)
    groups: dict[tuple[str, str], list[AssayResult]] = {}
    warned_unlinked: set[str] = set()
    for r in results:
        k = (r.compound_id if key == "compound_id" else r.compound_ref) or r.compound_ref or ""
        if key == "compound_id" and not r.compound_id and k not in warned_unlinked:
            warned_unlinked.add(k)
            issues.append(ValidationIssue(severity="warning", code="unlinked_result", refs=[k],
                                          message=f"result for {k!r} has no compound_id; keyed by its reference"))
        groups.setdefault((k, r.assay_id), []).append(r)

    cells: dict[tuple[str, str], Cell] = {}
    for (comp, assay), rs in groups.items():
        cell = _bin_group(comp, assay, rs, bmap.get(assay), aggregate, default_unit, issues)
        cells[(comp, assay)] = cell

    comps = list(dict.fromkeys(c for c, _ in groups))
    assays = sorted({a for _, a in groups} | set(bmap))
    cols = pd.MultiIndex.from_product([assays, FIELDS])
    rows = {c: {} for c in comps}
    for (comp, assay), cell in cells.items():
        rows[comp].update({(assay, "category"): cell.category, (assay, "value_nM"): cell.value_nM,
                           (assay, "raw"): cell.raw, (assay, "n"): cell.n, (assay, "warning"): ";".join(cell.warnings)})
    table = pd.DataFrame.from_dict(rows, orient="index", columns=cols) if comps else pd.DataFrame(columns=cols)
    return BinningResult(table, cells, issues)


def _warn(issues: list[ValidationIssue], cell: Cell, code: str, comp: str, assay: str, msg: str) -> Cell:
    issues.append(ValidationIssue(severity="warning", code=code, refs=[comp, assay],
                                  message=f"{comp} / {assay}: {msg}"))
    cell.warnings.append(code)
    cell.category, cell.status = UNCLASSIFIED, "unclassified"
    return cell


def _bin_group(comp: str, assay: str, rs: list[AssayResult], bins: Optional[list[_Bin]],
               aggregate: str | Mapping[str, str], default_unit: Optional[str], issues: list[ValidationIssue]) -> Cell:
    raws = list(dict.fromkeys(r.raw if r.raw else _fmt(r) for r in rs))
    cell = Cell(None, "nd", raw=" | ".join(x for x in raws if x))
    if bins is None:
        return _warn(issues, cell, "no_bins_for_assay", comp, assay, "no categories are defined for this assay")

    valued = [r for r in rs if r.value is not None]
    labels = {r.category for r in rs if r.value is None and r.category}
    if not valued:
        if not labels:
            return cell  # ND / blank: explicit 'no data', no category
        if len(labels) > 1:
            return _warn(issues, cell, "conflicting_results", comp, assay, f"different published classes {sorted(labels)}")
        lab = next(iter(labels))
        if lab in {b.label for b in bins}:
            cell.category, cell.status, cell.n = lab, "classified", len(rs)
            return cell
        return _warn(issues, cell, "class_label_unknown", comp, assay, f"published class {lab!r} is not one of the bins")

    pts: list[float] = []
    lo, hi, n_pts, qual = -INF, INF, 0, False
    kind_range = False
    for r in valued:
        unit = r.unit or default_unit
        if unit is None:
            return _warn(issues, cell, "unit_missing", comp, assay, "result has no unit (never assumed)")
        v = to_nM(r.value, unit)
        if v is None:
            return _warn(issues, cell, "unit_unknown", comp, assay, f"unit {unit!r} is not a concentration unit")
        v = _r(v)
        if r.relation == "=":
            pts.append(v)
            n_pts += r.n_replicates or 1
        elif r.relation == "<":
            hi, qual = min(hi, v), True
        elif r.relation == ">":
            lo, qual = max(lo, v), True
        elif r.relation == "range":
            vm = to_nM(r.value_max, unit)
            if vm is None:
                return _warn(issues, cell, "unit_unknown", comp, assay, f"unit {unit!r} is not a concentration unit")
            lo, hi, kind_range = max(lo, v), min(hi, _r(vm)), True
    cell.n = n_pts or len(valued)
    if lo > hi:
        return _warn(issues, cell, "conflicting_results", comp, assay, "qualifiers/ranges do not overlap")

    if pts:
        method = aggregate if isinstance(aggregate, str) else aggregate.get(assay, "geomean")
        if method == "geomean":
            if any(p <= 0 for p in pts):
                return _warn(issues, cell, "geomean_nonpositive", comp, assay,
                             "geometric mean needs positive values; use aggregate='mean' if that is intended")
            value = _r(math.exp(mean(math.log(p) for p in pts)))
        elif method == "mean":
            value = _r(mean(pts))
        elif method == "median":
            value = _r(median(pts))
        else:
            raise ValueError(f"unknown aggregate {method!r}")
        if not (lo <= value <= hi):
            return _warn(issues, cell, "qualifier_conflict", comp, assay,
                         f"measured value {value:g} nM contradicts a qualifier/range of the same compound")
        cell.value_nM = value
        label = _classify(value, value, True, bins)
        if label is None:
            return _warn(issues, cell, "value_in_gap", comp, assay, f"{value:g} nM falls between categories")
    else:
        label = _classify(lo, hi, False, bins)
        if label is None:
            code = "range_spans_bins" if kind_range and not qual else "qualifier_ambiguous"
            return _warn(issues, cell, code, comp, assay,
                         f"the interval ({'-inf' if lo == -INF else f'{lo:g}'}, {'+inf' if hi == INF else f'{hi:g}'}) nM "
                         "is not inside a single category; not guessed")
    cell.category, cell.status = label, "classified"
    return cell


def _fmt(r: AssayResult) -> str:
    if r.value is None:
        return ""
    rel = {"=": "", "<": "<", ">": ">", "range": ""}[r.relation]
    val = f"{r.value:g}" + (f"-{r.value_max:g}" if r.relation == "range" and r.value_max is not None else "")
    return f"{rel}{val} {r.unit or ''}".strip()


# ------------------------------------------------------------------ legend and bins from text
def _num(x: float) -> str:
    return f"{x:g}"


def legend_text(bins: Iterable[ActivityBin], measure: str = "IC50") -> str:
    """'A: IC50 < 100 nM; B: 100 nM <= IC50 < 1000 nM; C: IC50 >= 1000 nM' for the legend under an Examples table."""
    bs = list(bins)
    if len({b.assay_id for b in bs}) > 1:
        raise ValueError("legend_text takes the bins of ONE assay")
    nm = {b.label: b for b in bs}
    order = sorted(bs, key=lambda b: (-INF if b.min is None else to_nM(b.min, b.unit) or 0.0))
    parts = []
    for b in order:
        u = b.unit
        if b.min is None and b.max is None:
            parts.append(f"{b.label}: any {measure}")
        elif b.min is None:
            parts.append(f"{b.label}: {measure} < {_num(b.max)} {u}")
        elif b.max is None:
            parts.append(f"{b.label}: {measure} \u2265 {_num(b.min)} {u}")
        else:
            parts.append(f"{b.label}: {_num(b.min)} {u} \u2264 {measure} < {_num(b.max)} {u}")
    del nm
    return "; ".join(parts)


_TOKEN = re.compile(r"^\s*(?P<label>[^:]+?)\s*:\s*(?P<body>.+?)\s*$")
_NUM = r"\d+(?:\.\d+)?"
_UNITS = r"(?P<unit>[pnu\u00b5\u03bcm]M)?"


def parse_bins_spec(spec: str, assay_id: str, unit: str = "nM") -> list[ActivityBin]:
    """'A: <100; B: 100-1000; C: >1000' (optionally with units: 'A: <0.1 uM; B: >=0.1 uM') -> list[ActivityBin].
    Bounds follow the library semantics: lower inclusive, upper exclusive ('<=' is not supported)."""
    out: list[ActivityBin] = []
    for part in re.split(r"[;\n]", spec):
        if not part.strip():
            continue
        m = _TOKEN.match(part)
        if not m:
            raise ValueError(f"cannot read bin {part!r}")
        body = m["body"]
        u = unit
        mu = re.search(rf"\s*([pnu\u00b5\u03bcm]M)\s*$", body)
        if mu:
            u = {"\u00b5M": "uM", "\u03bcM": "uM"}.get(mu.group(1), mu.group(1))
            body = body[:mu.start()]
        body = body.strip()
        if (r := re.fullmatch(rf"<\s*({_NUM})", body)):
            out.append(ActivityBin(label=m["label"], max=float(r.group(1)), unit=u, assay_id=assay_id))
        elif (r := re.fullmatch(rf"(?:>=|>)\s*({_NUM})", body)):
            out.append(ActivityBin(label=m["label"], min=float(r.group(1)), unit=u, assay_id=assay_id))
        elif (r := re.fullmatch(rf"({_NUM})\s*[-\u2013]\s*({_NUM})", body)):
            out.append(ActivityBin(label=m["label"], min=float(r.group(1)), max=float(r.group(2)), unit=u,
                                   assay_id=assay_id))
        else:
            raise ValueError(f"cannot read bin {part!r} (use '<X', '>=X' or 'A-B')")
    return out
