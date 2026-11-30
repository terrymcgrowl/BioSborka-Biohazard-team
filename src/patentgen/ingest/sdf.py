"""SDF ingest: sanitize with RDKit, canonical SMILES + InChIKey, keep every property; never invent identifiers."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from rdkit import Chem, RDLogger
from rdkit.Chem.inchi import MolToInchiKey

from patentgen.models import Compound, Source, ValidationIssue

_NAME_KEYS = re.compile(r"(^|_)(name|iupac|synonym|title)s?$", re.I)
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
