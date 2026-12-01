"""SDF ingest: sanitize with RDKit, canonical SMILES + InChIKey, keep every property; never invent identifiers."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem.inchi import MolToInchiKey

from patentgen.models import AssayResult, Compound, Source, ValidationIssue

_NAME_KEYS = re.compile(r"(^|_)(name|iupac|synonym|title)s?$", re.I)
_UNIT_SUFFIX = re.compile(r"[_\s(]+(nM|uM|µM|μM|mM|pM|%)\)?$", re.I)
_CODE_KEYS = re.compile(r"(code|cmpd|compound|(^|_)id$|number|(^|_)no\.?$|label|batch_id|ref)", re.I)


@dataclass
class SdfRecord:
    compound: Compound
    props: dict[str, str]
    source: Source
    index: int  # 1-based position in the file
    title: str = ""


def _split_records(text: str) -> list[str]:
    parts = text.replace("\r\n", "\n").split("$$$$\n")
    return [p for p in parts if p.strip()]


def read_sdf(path: str | Path, *, root: Optional[str | Path] = None) -> tuple[list[SdfRecord], list[ValidationIssue]]:
    """Return (records, issues). Unparsable records are reported and skipped; nothing is repaired silently."""
    path = Path(path)
    rel = path.relative_to(root).as_posix() if root else path.name
    issues: list[ValidationIssue] = []
    blocks = _split_records(path.read_text(encoding="utf-8", errors="replace"))
    RDLogger.DisableLog("rdApp.*")
    try:
        parsed: list[tuple[int, str, Chem.Mol, dict[str, str]]] = []
        for i, block in enumerate(blocks, 1):
            mol = Chem.MolFromMolBlock(block.split("M  END")[0] + "M  END\n", sanitize=True)
            if mol is None:
                issues.append(ValidationIssue(severity="error", code="sdf_unparsable",
                                              message=f"{rel}: record {i} could not be parsed/sanitized and was skipped",
                                              refs=[f"{rel}:record {i}"]))
                continue
            props = _read_props(block)
            title = block.split("\n", 1)[0].strip()
            parsed.append((i, title, mol, props))
    finally:
        RDLogger.EnableLog("rdApp.*")

    titles = [t for _, t, _, _ in parsed if t]
    generic = bool(titles) and ((len(titles) > 1 and len(set(titles)) == 1) or
                                any(t.lower() == path.name.lower() or t.lower().endswith(".sdf") for t in titles))
    if generic:
        issues.append(ValidationIssue(severity="info", code="sdf_title_not_a_code",
                                      message=f"{rel}: record titles look like a file name ({titles[0]!r}), not codes",
                                      refs=[rel]))
    records: list[SdfRecord] = []
    for i, title, mol, props in parsed:
        codes: list[str] = [] if (generic or not title) else [title]
        names: list[str] = []
        for k, v in props.items():
            v = v.strip()
            if not v:
                continue
            if _NAME_KEYS.search(k):
                names.append(v)
            elif _CODE_KEYS.search(k) and v not in codes:
                codes.append(v)
        smiles = Chem.MolToSmiles(mol)
        loc = f"record {i}"
        if "." in smiles:
            issues.append(ValidationIssue(severity="info", code="sdf_multi_fragment",
                                          message=f"{rel}: {loc} has several fragments (salt/solvate?); not merged",
                                          refs=[f"{rel}:{loc}"]))
        records.append(SdfRecord(
            compound=Compound(id=f"sdf:{path.stem}:{i}", smiles=smiles, inchikey=MolToInchiKey(mol),
                              source_codes=codes, names=names),
            props=props, source=Source(file=rel, location=loc), index=i, title=title))
    return records, issues


def _read_props(block: str) -> dict[str, str]:
    props: dict[str, str] = {}
    lines = block.split("\n")
    i = 0
    while i < len(lines):
        m = re.match(r"^>\s+(?:<([^>]+)>|\(\d+\)\s*<([^>]+)>)", lines[i])
        if m:
            key = (m.group(1) or m.group(2)).strip()
            vals = []
            i += 1
            while i < len(lines) and lines[i].strip():
                vals.append(lines[i].rstrip())
                i += 1
            props[key] = "\n".join(vals)
        i += 1
    return props


def assay_results(records: list[SdfRecord]) -> tuple[list[AssayResult], list[ValidationIssue]]:
    """Activity stored as SDF fields (e.g. 'USP1_IC50_nM' -> assay 'usp1_ic50', unit nM). A '<name>_Category' field
    is read only when there is no numeric field for the same assay; values are parsed like table cells."""
    from patentgen.ingest.tables import ASSAY_KW, NOT_ASSAY_KW, slug
    from patentgen.ingest.values import normalize_unit, parse_value

    results: list[AssayResult] = []
    issues: list[ValidationIssue] = []
    for r in records:
        fields: dict[str, tuple[str, str | None, str]] = {}  # assay_id -> (key, unit, kind)
        for k in r.props:
            if _NAME_KEYS.search(k) or _CODE_KEYS.search(k) or NOT_ASSAY_KW.search(k) or not ASSAY_KW.search(k):
                continue
            m = _UNIT_SUFFIX.search(k)
            base, unit = (k[:m.start()], normalize_unit(m.group(1))) if m else (k, None)
            is_cat = bool(re.search(r"[_\s](category|class|bin)$", base, re.I))
            aid = slug(re.sub(r"[_\s](category|class|bin)$", "", base, flags=re.I))
            if aid not in fields or fields[aid][2] == "class":
                fields[aid] = (k, unit, "class" if is_cat else "value")
        ref = r.compound.source_codes[0] if r.compound.source_codes else None
        for aid, (k, unit, kind) in fields.items():
            raw = r.props[k].strip()
            if not raw:
                continue
            pv = parse_value(raw, default_unit=unit)
            kw: dict = {}
            if kind == "class" or pv.kind == "class":
                kw = dict(category=raw)
            elif pv.kind == "value":
                kw = dict(relation=pv.relation, value=pv.value, value_max=pv.value_max, unit=pv.unit)
            elif pv.kind == "unparsed":
                issues.append(ValidationIssue(severity="warning", code="value_unparsed",
                                              message=f"{r.source.file}: {r.source.location} <{k}> = {raw!r} "
                                                      "was not understood; kept as raw text", refs=[r.compound.id]))
            results.append(AssayResult(compound_ref=ref, compound_id=None if ref else r.compound.id, assay_id=aid,
                                       raw=raw, source=Source(file=r.source.file,
                                                              location=f"{r.source.location} <{k}>"), **kw))
    return results, issues
