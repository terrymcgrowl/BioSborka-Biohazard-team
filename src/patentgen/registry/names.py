"""Names -> structures (OPSIN, offline) and product names found in synthesis text."""
from __future__ import annotations

import re
import shutil
import warnings
from typing import Optional, Protocol

from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors
from rdkit.Chem.inchi import MolToInchiKey


class Converter(Protocol):
    def to_smiles(self, name: str) -> Optional[str]: ...


class NoConverter:
    def to_smiles(self, name: str) -> Optional[str]:
        return None


def opsin_available() -> bool:
    try:
        import py2opsin  # noqa: F401
    except ImportError:
        return False
    return shutil.which("java") is not None


def name_candidates(name: str) -> list[str]:
    return list(dict.fromkeys([name, re.sub(r"(?<=[a-z])-(?=[a-z])", "", name), name.replace(" ", "")]))


class OpsinConverter:
    """name -> SMILES via a local OPSIN (py2opsin, Java). Tries a few spelling repairs; results are cached."""

    def __init__(self) -> None:
        self._cache: dict[str, Optional[str]] = {}

    def to_smiles(self, name: str) -> Optional[str]:
        if name not in self._cache:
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
        return self._cache[name]


def largest_fragment(mol):
    """Fragment with most heavy atoms (salts/solvates dropped); ties keep the first fragment."""
    frags = Chem.GetMolFrags(mol, asMols=True)
    return max(frags, key=lambda m: m.GetNumHeavyAtoms()) if len(frags) > 1 else mol


def mol_from_smiles(smi: Optional[str]):
    if not smi:
        return None
    RDLogger.DisableLog("rdApp.*")
    try:
        return Chem.MolFromSmiles(smi)
    finally:
        RDLogger.EnableLog("rdApp.*")


def inchikey(mol) -> str:
    return MolToInchiKey(mol)


def parent_key(mol) -> str:
    """InChIKey of the largest fragment (salts/solvates removed)."""
    return MolToInchiKey(largest_fragment(mol))


def mh_of(mol) -> float:
    return Descriptors.ExactMolWt(mol) + 1.007276


_NAME_BAD = re.compile(r"[=;]|\b(mg|mmol|mL|was|were|stirred|added)\b")


def looks_like_name(text: str) -> bool:
    t = text.strip()
    if not 8 <= len(t) <= 600 or t.endswith("."):
        return False
    if re.match(r"^(LCMS|HPLC|1H|13C|Table|Example|To|The|A|An|Then|After|Method|Yield|MS)\b", t) or _NAME_BAD.search(t):
        return False
    return len(t.split()) <= 4 and bool(re.search(r"[A-Za-z]{3,}", t)) and bool(re.search(r"[-(),\[\]\d]", t))


def product_name_from_text(text: str) -> Optional[str]:
    """Last paragraph of a synthesis block that looks like a chemical name (None if there is none)."""
    names = [p.strip() for p in re.split(r"\n\s*\n", text) if looks_like_name(" ".join(p.split()))]
    return " ".join(names[-1].split()) if names else None
