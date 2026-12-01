"""K1 part 1: fragment library per substituent class.

Every fragment is a SMILES with one attachment point ``*``. Open-chain classes (alkyl, alkoxy, ...) are
generated algorithmically from a small set of skeletons; rings and heteroaryls come from a hand-checked list.
The library is the sampling vocabulary of :mod:`patentgen.scope.sampler`, not a chemistry database: it says
what the Markush classes *could* allow, so coverage metrics stay comparable between variants.
"""
from __future__ import annotations

from functools import lru_cache

from rdkit import Chem

from patentgen.markush.core import classify_group

# Hand-checked fragments that cannot be enumerated sensibly (rings, heteroaryls, common amides/amines).
_HAND: dict[str, tuple[str, ...]] = {
    "halo": ("*F", "*Cl", "*Br", "*I"),
    "hydroxy": ("*O",),
    "cyano": ("*C#N",),
    "nitro": ("*[N+](=O)[O-]",),
    "oxo": ("*=O",),
    "sulfanyl": ("*S",),
    "amino": ("*N", "*NC", "*N(C)C", "*NCC", "*N(C)CC", "*NC(C)C", "*NC1CC1"),
    "amido": ("*NC=O", "*NC(=O)C", "*C(=O)N", "*C(=O)NC", "*C(=O)N(C)C", "*C(=O)NCC", "*C(=O)NC1CC1"),
    "carbamoyl": ("*C(=O)N", "*C(=O)NC", "*C(=O)N(C)C"),
    "acyl": ("*C=O", "*C(=O)C", "*C(=O)CC", "*C(=O)C(C)C"),
    "carboxy": ("*C(=O)O", "*C(=O)OC", "*C(=O)OCC"),
    "sulfonyl": ("*S(C)(=O)=O", "*S(=O)(=O)CC", "*S(=O)(=O)N", "*S(=O)(=O)N(C)C"),
    "aryl": ("*c1ccccc1", "*c1ccc(F)cc1", "*c1ccc(Cl)cc1", "*c1ccc(C)cc1", "*c1ccc(OC)cc1", "*c1cccc(F)c1",
             "*c1ccccc1C", "*c1ccc(C#N)cc1"),
    "heteroaryl": ("*c1ccncc1", "*c1ccccn1", "*c1cccnc1", "*c1ccnc(C)c1", "*c1cnc(N)nc1", "*n1cccn1", "*c1cn[nH]c1",
                   "*c1cnc[nH]1", "*c1ccco1", "*c1ccc(C)o1", "*c1cccs1", "*c1ccc(C)s1", "*c1nnc(C)o1", "*c1nc(C)no1",
                   "*c1ncccn1", "*c1cncnc1"),
    "heterocycloalkyl": ("*N1CCCC1", "*N1CCCCC1", "*N1CCOCC1", "*N1CCN(C)CC1", "*C1CCOC1", "*C1COC1", "*C1CCOCC1",
                         "*N1CCS(=O)(=O)CC1"),
    "arylalkyl": ("*Cc1ccccc1", "*CCc1ccccc1", "*Cc1ccc(F)cc1"),
    "heteroarylalkyl": ("*Cc1ccncc1", "*Cc1cccnc1", "*CCc1ccncc1"),
}

_ALKYL = ("*C", "*CC", "*CCC", "*C(C)C", "*CCCC", "*CC(C)C", "*C(C)(C)C", "*C(C)CC", "*CCCCC", "*CC(C)CC",
          "*CC(C)(C)C", "*CCCCCC")
_HALOALKYL = ("*CF", "*C(F)F", "*C(F)(F)F", "*CCl", "*CC(F)(F)F", "*CC(F)F")
_ALKENYL = ("*C=C", "*CC=C", "*C=CC", "*C(=C)C", "*CCC=C")
_ALKYNYL = ("*C#C", "*CC#C", "*C#CC")
_CYCLOALKYL = ("*C1CC1", "*C1CCC1", "*C1CCCC1", "*C1CCCCC1", "*C1CCCCCC1", "*C1CCCCCCC1")
_HETEROALKYL = ("*CO", "*CCO", "*COC", "*CCOC", "*CN", "*CCN", "*CS", "*CCSC")


def _prefixed(frags: tuple[str, ...], head: str) -> tuple[str, ...]:
    return tuple(head + f[1:] for f in frags)


@lru_cache(maxsize=1)
def library() -> dict[str, tuple[str, ...]]:
    """``{substituent class type: fragments}``; every fragment is a valid SMILES with one ``*``."""
    lib: dict[str, tuple[str, ...]] = dict(_HAND)
    lib["hydrogen"] = ("*[H]",)
    lib["alkyl"] = _ALKYL
    lib["haloalkyl"] = _HALOALKYL
    lib["alkenyl"] = _ALKENYL
    lib["alkynyl"] = _ALKYNYL
    lib["cycloalkyl"] = _CYCLOALKYL
    lib["heteroalkyl"] = _HETEROALKYL
    lib["alkoxy"] = _prefixed(_ALKYL, "*O")
    lib["aryloxy"] = ("*Oc1ccccc1", "*Oc1ccc(F)cc1", "*Oc1ccccn1")
    lib["cycloalkylalkyl"] = _prefixed(_CYCLOALKYL, "*C")
    lib["heterocycloalkylalkyl"] = _prefixed(_HAND["heterocycloalkyl"], "*C")
    return {k: tuple(dict.fromkeys(v)) for k, v in lib.items()}


@lru_cache(maxsize=4096)
def _classified(fragment: str) -> tuple[str, int, int] | None:
    """``(type, min_c, max_c)`` of a fragment as ``classify_group`` sees it, or ``None`` if it does not parse."""
    try:
        cls = classify_group(fragment.replace("*", "[*:1]", 1))
    except ValueError:
        return None
    return cls.type, cls.min_c, cls.max_c if cls.max_c is not None else cls.min_c


def fragments_for(cls, *, limit: int | None = None) -> list[str]:
    """Fragments of the library that ``cls`` (a :class:`markush.core.SubstituentClass`) actually accepts.

    The candidates are the library entries of the class type, filtered by the carbon range of ``cls`` and
    re-checked with ``classify_group`` so a fragment is never counted under a class that would reject it.
    For ``literal`` classes the SMARTS of the class is the only fragment.
    """
    if cls.type == "literal":
        return [cls.smarts] if cls.smarts else []
    if cls.type == "hydrogen":
        return ["*[H]"]
    out: list[str] = []
    lo, hi = cls.min_c, cls.max_c
    for frag in library().get(cls.type, ()):
        info = _classified(frag)
        if info is None:
            continue
        typ, fmin, fmax = info
        if typ != cls.type and not (cls.optionally_substituted and typ in ("haloalkyl", "heteroalkyl")):
            continue
        if fmin < lo or (hi is not None and fmax > hi):
            continue
        out.append(frag)
        if limit is not None and len(out) >= limit:
            break
    return out


def as_mol(fragment: str, map_num: int = 1) -> Chem.Mol | None:
    """Fragment as a molecule whose attachment point carries ``map_num`` (for molzip)."""
    mol = Chem.MolFromSmiles(fragment.replace("*", f"[*:{map_num}]", 1))
    return mol
