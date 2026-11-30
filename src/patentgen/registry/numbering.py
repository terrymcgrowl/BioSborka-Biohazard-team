"""Patent numbering 1..N (deterministic, gapless) and {{cmpd:ID}} placeholder rendering."""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Callable, Mapping, Optional

from rdkit.Chem.Scaffolds import MurckoScaffold

from patentgen.models import Compound
from patentgen.registry.codes import is_digits_only, norm_code
from patentgen.registry.core import Registry
from patentgen.registry.names import largest_fragment, mol_from_smiles

ORDERS = ("source", "synthesis", "series", "activity")


def _scaffold(c: Compound) -> str:
    m = mol_from_smiles(c.smiles)
    if m is None:
        return f"?{c.id}"
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=largest_fragment(m))
    except Exception:
        return f"?{c.id}"


def assign_numbers(reg: Registry, order: str = "source", *, only: Optional[Callable[[Compound], bool]] = None,
                   activity_keys: Optional[Mapping[str, float]] = None) -> dict[str, int]:
    """Assign patent numbers 1..N. order: source (registry order) | synthesis (order of first synthesis record,
    compounds without one last) | series (same Murcko scaffold together, groups by first appearance) |
    activity (ascending activity_keys, e.g. IC50 in nM = most potent first; no data last). Ties keep source order."""
    if order not in ORDERS:
        raise ValueError(f"order must be one of {ORDERS}")
    pos = {c.id: i for i, c in enumerate(reg.compounds)}
    pool = [c for c in reg.compounds if only is None or only(c)]
    if order == "synthesis":
        pool.sort(key=lambda c: (reg.first_synthesis.get(c.id, 10**9), pos[c.id]))
    elif order == "series":
        first: dict[str, int] = {}
        for c in pool:
            first.setdefault(_scaffold(c), pos[c.id])
        pool.sort(key=lambda c: (first[_scaffold(c)], pos[c.id]))
    elif order == "activity":
        keys = activity_keys or {}
        pool.sort(key=lambda c: (keys.get(c.id) is None, keys.get(c.id) or 0.0, pos[c.id]))
    nums = {c.id: i for i, c in enumerate(pool, 1)}
    reg.compounds = [c.model_copy(update={"patent_number": nums.get(c.id)}) for c in reg.compounds]
    reg.numbering = nums
    return nums


@dataclass
class RenderResult:
    text: str
    unresolved: list[str] = field(default_factory=list)  # placeholder ids with no number
    leftover: list[tuple[str, int]] = field(default_factory=list)  # (source code still in the text, occurrences)


_PH = re.compile(r"\{\{\s*cmpd\s*:\s*([^{}]+?)\s*\}\}")


def render_placeholders(text: str, numbering: Mapping[str, int], *, code_to_number: Optional[Mapping[str, int]] = None,
                        ) -> RenderResult:
    """Replace {{cmpd:ID}} by the patent number. Unknown ids stay in the text and are listed in `unresolved`.
    With `code_to_number` (Registry.code_to_number()) also reports source codes that are still in the text
    (stale numbering). Codes that equal the compound's new number ('Example 12' for compound 12) and codes that are
    only digits cannot be told from legitimate text and are not reported."""
    unresolved: list[str] = []

    def sub(m: re.Match) -> str:
        cid = m.group(1)
        if cid in numbering:
            return str(numbering[cid])
        unresolved.append(cid)
        return m.group(0)

    out = _PH.sub(sub, text)
    leftover: list[tuple[str, int]] = []
    for code, n in sorted((code_to_number or {}).items()):
        if is_digits_only(code) or norm_code(code) == str(n):
            continue
        hits = re.findall(rf"(?<![\w-]){re.escape(code)}(?![\w])", out, flags=re.I)
        if hits:
            leftover.append((code, len(hits)))
    return RenderResult(out, unresolved, leftover)
