"""Markush core (task B1): common core, R-group decomposition, substituent classes, coverage check.

Everything here is deterministic RDKit/pandas-free code. No LLM is used: structures, groups,
classes, size ranges and coverage are computed from the molecules only.

Pipeline::

    mols -> standardize_mol (salts, charges, canonical tautomer, stereo removed)
         -> find_common_core (rdFMCS, ringMatchesRingOnly + completeRingsOnly)
         -> decompose (RGroupDecomposition; core SMARTS with attachment points [*:n])
         -> build_spec (MarkushSpec: variables with allowed SubstituentClass lists)
         -> covers(spec, mol) -> (bool, reasons)

Stereochemistry is NOT modelled: it is removed from the working copy of every molecule
(an info issue STEREO_IGNORED is reported). Enantiomers and E/Z isomers are therefore
indistinguishable for decomposition and coverage.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Literal, Sequence

from pydantic import BaseModel, ConfigDict, Field, model_validator
from rdkit import Chem
from rdkit.Chem import rdFMCS
from rdkit.Chem import rdRGroupDecomposition as rgd
from rdkit.Chem.MolStandardize import rdMolStandardize

from patentgen import models as pg_models
from patentgen.models import ValidationIssue

__all__ = [
    "SubstituentClass",
    "Variable",
    "Closure",
    "MarkushSpec",
    "CoreResult",
    "CompoundDecomposition",
    "DecompositionResult",
    "MarkushResult",
    "standardize_mol",
    "prepare_series",
    "find_common_core",
    "decompose",
    "build_spec",
    "build_markush",
    "classify_group",
    "covers",
    "validate_spec",
    "to_models_spec",
]

VariableKind = Literal["substituent", "ring", "atom", "index"]

#: types without a carbon-size range in their label
_NO_SIZE_TYPES = frozenset({"hydrogen", "halo", "hydroxy", "oxo", "thioxo", "cyano", "nitro"})
#: types whose attachment atom is a ring atom
_RING_TYPES = frozenset({"aryl", "heteroaryl", "cycloalkyl", "heterocycloalkyl"})
#: allowed type -> additional group types it covers when it is optionally substituted
_SUBSUMES: dict[str, frozenset[str]] = {"alkyl": frozenset({"haloalkyl"})}
_HALOGENS = frozenset({9, 17, 35, 53})


# =============================================================================== spec models
class _Spec(BaseModel):
    model_config = ConfigDict(extra="forbid", validate_assignment=True)


class SubstituentClass(_Spec):
    """A class of substituents: a type (alkyl, cycloalkyl, heteroaryl, halo, ... or ``literal``),
    a carbon-count range (C1-6), an optionally-substituted flag and an optional SMARTS.

    The SMARTS is anchored on the attachment point written as a dummy atom ``[#0]`` (``[*]``).
    For ``type='literal'`` the SMARTS/SMILES is mandatory and means the exact group.
    NB: this is NOT ``patentgen.models.SubstituentClass`` (see :func:`to_models_spec`).
    """

    type: str
    min_c: int = Field(default=0, ge=0)
    max_c: int | None = Field(default=None, ge=0)
    optionally_substituted: bool = False
    smarts: str | None = None

    @model_validator(mode="after")
    def _check(self) -> SubstituentClass:
        if self.max_c is not None and self.min_c > self.max_c:
            raise ValueError("min_c must be <= max_c")
        return self

    @property
    def label(self) -> str:
        """Human-readable class name, e.g. ``'C1-6 alkyl'`` or ``'C6-9 aryl, optionally substituted'``."""
        if self.type in ("literal", "other"):
            return f"group {self.smarts}" if self.smarts else "specific group"
        if self.type in _NO_SIZE_TYPES:
            size = ""
        elif self.max_c is None:
            size = f"C{self.min_c}+ "
        elif self.min_c == self.max_c:
            size = f"C{self.min_c} "
        else:
            size = f"C{self.min_c}-{self.max_c} "
        sub = ", optionally substituted" if self.optionally_substituted else ""
        return f"{size}{self.type}{sub}"


class Variable(_Spec):
    """A Markush variable. ``position`` is the atom-map number of its attachment point ``[*:n]``
    in the core SMARTS. kind: substituent | ring | atom | index (atom/index are only carried,
    see :func:`validate_spec`)."""

    name: str
    kind: VariableKind = "substituent"
    allowed: list[SubstituentClass] = Field(default_factory=list)
    position: int | None = None
    description: str | None = None


class Closure(_Spec):
    """R-groups that jointly form a ring (e.g. R1 and R2 fused into a cyclopentane)."""

    variables: list[str] = Field(min_length=2)
    ring_sizes: list[int] = Field(default_factory=list)  # empty = any size
    description: str | None = None


class MarkushSpec(_Spec):
    """core SMARTS (with attachment points) + variables + ring closures + glossary."""

    core_smarts: str
    variables: dict[str, Variable] = Field(default_factory=dict)
    closures: list[Closure] = Field(default_factory=list)
    glossary: dict[str, str] = Field(default_factory=dict)

    @model_validator(mode="after")
    def _check(self) -> MarkushSpec:
        for key, var in self.variables.items():
            if key != var.name:
                raise ValueError(f"variable key {key!r} differs from its name {var.name!r}")
        for clo in self.closures:
            unknown = [v for v in clo.variables if v not in self.variables]
            if unknown:
                raise ValueError(f"closure refers to unknown variables {unknown}")
        return self


# =============================================================================== result containers
@dataclass
class CoreResult:
    smarts: str
    num_atoms: int
    num_bonds: int
    canceled: bool


@dataclass
class CompoundDecomposition:
    index: int  # position in the input list
    compound_id: str
    smiles: str  # standardized, non-isomeric
    groups: dict[str, str]  # 'R1' -> fragment SMILES, e.g. 'C[*:1]' or '[H][*:2]'
    classes: dict[str, SubstituentClass]


@dataclass
class DecompositionResult:
    core_query_smarts: str  # MCS core without attachment points
    core_smarts: str  # core with attachment points [*:n]
    positions: list[str]
    rows: list[CompoundDecomposition]
    unmatched: list[str]
    closures: dict[tuple[str, ...], set[int]] = field(default_factory=dict)  # variable set -> ring sizes
    issues: list[ValidationIssue] = field(default_factory=list)


@dataclass
class MarkushResult:
    spec: MarkushSpec
    decomposition: DecompositionResult
    core: CoreResult
    issues: list[ValidationIssue]


def _issue(sev: str, code: str, msg: str, ref: str = "") -> ValidationIssue:
    return ValidationIssue(severity=sev, code=code, message=msg, refs=[ref] if ref else [])  # type: ignore[arg-type]


# =============================================================================== standardization
def standardize_mol(
    mol: Chem.Mol, ref: str = "", *, canonical_tautomer: bool = True
) -> tuple[Chem.Mol | None, list[ValidationIssue]]:
    """Working copy of ``mol``: cleanup, largest (organic) fragment (salts stripped), neutralised,
    canonical tautomer, stereochemistry removed, no explicit H. The input is never modified.

    Returns ``(None, issues)`` with an error issue if standardization fails (never raises).
    Issues: SALT_STRIPPED (info), TAUTOMER_FAILED (warning), STEREO_IGNORED (info), STANDARDIZE_FAILED (error).
    """
    issues: list[ValidationIssue] = []
    try:
        work = Chem.Mol(mol)
        Chem.SanitizeMol(work)
        work = rdMolStandardize.Cleanup(work)
        frags = Chem.GetMolFrags(work, asMols=True)
        if len(frags) > 1:
            kept = rdMolStandardize.LargestFragmentChooser(preferOrganic=True).choose(work)
            kept_smi = Chem.MolToSmiles(kept)
            removed = [Chem.MolToSmiles(f) for f in frags]
            if kept_smi in removed:
                removed.remove(kept_smi)
            issues.append(_issue("info", "SALT_STRIPPED", f"stripped fragments: {'.'.join(removed)}", ref))
            work = kept
        work = rdMolStandardize.Uncharger().uncharge(work)
        if canonical_tautomer:
            try:
                work = rdMolStandardize.TautomerEnumerator().Canonicalize(work)
            except Exception as exc:  # noqa: BLE001 - RDKit raises assorted errors
                issues.append(_issue("warning", "TAUTOMER_FAILED", f"tautomer canonicalization failed: {exc}", ref))
        has_stereo = bool(Chem.FindMolChiralCenters(work, includeUnassigned=False, useLegacyImplementation=False)) or any(
            b.GetStereo() != Chem.BondStereo.STEREONONE for b in work.GetBonds()
        )
        if has_stereo:
            issues.append(_issue("info", "STEREO_IGNORED", "stereochemistry removed from the working copy", ref))
            Chem.RemoveStereochemistry(work)
        work = Chem.RemoveHs(work)
        Chem.SanitizeMol(work)
        return work, issues
    except Exception as exc:  # noqa: BLE001
        issues.append(_issue("error", "STANDARDIZE_FAILED", f"cannot standardize molecule: {exc}", ref))
        return None, issues


def prepare_series(
    mols: Sequence[Chem.Mol | None],
    ids: Sequence[str] | None = None,
    *,
    canonical_tautomer: bool = True,
) -> tuple[list[Chem.Mol | None], list[str], list[ValidationIssue]]:
    """Standardize every molecule; ``None`` entries (and failures) stay ``None`` with an error issue.

    Returns ``(standardized_mols, ids, issues)``; ids default to ``'m1', 'm2', ...``.
    """
    names = list(ids) if ids is not None else [f"m{i + 1}" for i in range(len(mols))]
    if len(names) != len(mols):
        raise ValueError("ids and mols must have the same length")
    out: list[Chem.Mol | None] = []
    issues: list[ValidationIssue] = []
    for m, name in zip(mols, names):
        if m is None:
            issues.append(_issue("error", "MOLECULE_MISSING", "molecule could not be parsed", name))
            out.append(None)
            continue
        std, iss = standardize_mol(m, name, canonical_tautomer=canonical_tautomer)
        out.append(std)
        issues.extend(iss)
    return out, names, issues


# =============================================================================== common core
def find_common_core(mols: Sequence[Chem.Mol], *, timeout: int = 30) -> CoreResult:
    """Maximum common substructure of ``mols`` (elements and bond orders must agree;
    ``ringMatchesRingOnly`` and ``completeRingsOnly`` are on, so rings are never cut).

    Returns a :class:`CoreResult`; ``smarts == ''`` / ``num_atoms == 0`` if there is no common core and
    ``canceled=True`` if the timeout was hit (the core is then only the best found so far).
    Raises ValueError for fewer than two molecules.
    """
    if len(mols) < 2:
        raise ValueError("at least two molecules are needed to find a common core")
    res = rdFMCS.FindMCS(
        list(mols),
        ringMatchesRingOnly=True,
        completeRingsOnly=True,
        atomCompare=rdFMCS.AtomCompare.CompareElements,
        bondCompare=rdFMCS.BondCompare.CompareOrder,
        timeout=timeout,
    )
    if res.numAtoms == 0:
        return CoreResult("", 0, 0, bool(res.canceled))
    smarts, n_atoms, n_bonds = _trim_partial_rings(res.smartsString)
    return CoreResult(smarts, n_atoms, n_bonds, bool(res.canceled))


def _trim_partial_rings(smarts: str) -> tuple[str, int, int]:
    """Drop core atoms that are ring atoms in every molecule but whose ring is not part of the core.

    ``completeRingsOnly`` only guards ring *bonds*: a lone atom of a ring that differs between the
    molecules survives in the MCS. Keeping it would cut that ring inside the R-groups (dangling
    aromatic bonds). After the removal the largest connected piece is kept.
    Returns (smarts, atoms, bonds).
    """
    q = Chem.MolFromSmarts(smarts)
    Chem.FastFindRings(q)
    ri = q.GetRingInfo()
    drop = [
        a.GetIdx()
        for a in q.GetAtoms()
        if "&R" in a.GetSmarts() and "&!R" not in a.GetSmarts() and ri.NumAtomRings(a.GetIdx()) == 0
    ]
    if not drop:
        return smarts, q.GetNumAtoms(), q.GetNumBonds()
    rw = Chem.RWMol(q)
    for idx in sorted(drop, reverse=True):
        rw.RemoveAtom(idx)
    pieces = Chem.GetMolFrags(rw.GetMol(), asMols=True, sanitizeFrags=False)
    best = max(pieces, key=lambda m: m.GetNumAtoms())
    return Chem.MolToSmarts(best), best.GetNumAtoms(), best.GetNumBonds()


_RING_FLAGS = re.compile(r"&!?[R@]")  # '&R', '&!R', '&@', '&!@' as written by rdFMCS


def _attach_points(query: Chem.Mol, labelled_core: Chem.Mol) -> tuple[str, dict[int, int]]:
    """Add ``[*:n]`` dummies to the core query where RGD placed R labels.

    Returns the SMARTS with attachment points and {map number -> query atom index}.
    """
    labelled_core.UpdatePropertyCache(strict=False)
    Chem.FastFindRings(labelled_core)
    # RGD's core lacks the ring/non-ring flags of the MCS query, so map atoms with a relaxed copy
    relaxed = Chem.MolFromSmarts(_RING_FLAGS.sub("", Chem.MolToSmarts(query)))
    match = labelled_core.GetSubstructMatch(relaxed) if relaxed is not None else ()
    if not match:
        raise ValueError("core query does not match the RGD core")
    inverse = {mol_idx: q_idx for q_idx, mol_idx in enumerate(match)}
    rw = Chem.RWMol(query)
    attach: dict[int, int] = {}
    for atom in labelled_core.GetAtoms():
        if atom.GetAtomicNum() != 0 or atom.GetAtomMapNum() <= 0:
            continue
        q_idx = inverse.get(atom.GetNeighbors()[0].GetIdx())
        if q_idx is None:
            continue
        new = rw.AddAtom(Chem.AtomFromSmarts(f"[*:{atom.GetAtomMapNum()}]"))
        rw.AddBond(q_idx, new, Chem.BondType.SINGLE)
        attach[atom.GetAtomMapNum()] = q_idx
    return Chem.MolToSmarts(rw), attach


def _strip_attachments(core: Chem.Mol) -> tuple[Chem.Mol, set[int]]:
    """Core without dummy atoms and the indices (in the stripped core) of former attachment atoms."""
    dummies = sorted((a.GetIdx() for a in core.GetAtoms() if a.GetAtomicNum() == 0), reverse=True)
    heads_old = {n.GetIdx() for d in dummies for n in core.GetAtomWithIdx(d).GetNeighbors()}
    rw = Chem.RWMol(core)
    for d in dummies:
        rw.RemoveAtom(d)
    shift = lambda i: i - sum(1 for d in dummies if d < i)  # noqa: E731
    return rw.GetMol(), {shift(i) for i in heads_old if i not in dummies}


# =============================================================================== classification
def _smiles_keep_h(smiles: str) -> Chem.Mol | None:
    """Parse a fragment SMILES keeping explicit H (``[H][*:1]`` must stay a hydrogen group)."""
    params = Chem.SmilesParserParams()
    params.removeHs = False
    return Chem.MolFromSmiles(smiles, params)


def _parse_fragment(fragment: str | Chem.Mol) -> Chem.Mol:
    if isinstance(fragment, Chem.Mol):
        mol = Chem.Mol(fragment)
    else:
        mol = _smiles_keep_h(fragment)
        if mol is None:
            raise ValueError(f"cannot parse fragment {fragment!r}")
    Chem.RemoveStereochemistry(mol)
    return mol


def _canon(mol: Chem.Mol) -> str:
    m = Chem.Mol(mol)
    for a in m.GetAtoms():
        a.SetAtomMapNum(0)
    return Chem.MolToSmiles(m, isomericSmiles=False)


def _ring_systems(mol: Chem.Mol) -> list[set[int]]:
    """Fused/bridged ring systems (rings sharing >= 2 atoms are merged; spiro stays separate)."""
    systems: list[set[int]] = []
    for ring in mol.GetRingInfo().AtomRings():
        cur = set(ring)
        merged = [s for s in systems if len(s & cur) >= 2]
        for s in merged:
            cur |= s
            systems.remove(s)
        systems.append(cur)
    return systems


def _system_of(systems: list[set[int]], idx: int) -> set[int] | None:
    return next((s for s in systems if idx in s), None)


_FUNCTIONAL: list[tuple[str, Chem.Mol, int | None]] = []  # (type, query, max heavy atoms or None)
for _typ, _sma, _maxh in (
    ("cyano", "[#0]-C#N", 2),
    ("nitro", "[#0]-[N+](=O)[O-]", 3),
    ("nitro", "[#0]-N(=O)=O", 3),
    ("carboxy", "[#0]-C(=O)[OX2]", None),
    ("carbamoyl", "[#0]-C(=O)[NX3]", None),
    ("acyl", "[#0]-C(=O)[#6]", None),
    ("sulfonyl", "[#0]-S(=O)(=O)", None),
    ("aryloxy", "[#0]-[OX2]-a", None),
    ("sulfanyl", "[#0]-[SX2]-[#6]", None),
):
    _q = Chem.MolFromSmarts(_sma)
    assert _q is not None, _sma
    _FUNCTIONAL.append((_typ, _q, _maxh))


def classify_group(fragment: str | Chem.Mol) -> SubstituentClass:
    """Classify one R-group fragment written with its attachment point(s) ``[*]`` / ``[*:n]``.

    Returns the most specific :class:`SubstituentClass` for this concrete group: ``min_c == max_c ==``
    number of carbon atoms, ``optionally_substituted`` is True if the group carries substituents on
    its parent skeleton (ring system, or linker + first ring system for arylalkyl types).
    Types: hydrogen, halo, hydroxy, oxo, thioxo, cyano, nitro, amino, alkoxy, aryloxy, sulfanyl,
    sulfonyl, carboxy, carbamoyl, acyl, alkyl, haloalkyl, heteroalkyl, alkenyl, alkynyl, cycloalkyl,
    heterocycloalkyl, aryl, heteroaryl, arylalkyl, heteroarylalkyl, cycloalkylalkyl,
    heterocycloalkylalkyl, closure (two or more attachment points = ring closure),
    other (anything else; ``smarts`` holds the exact group).
    Stereochemistry is ignored. Raises ValueError for an unparsable fragment or one without attachment point.
    """
    mol = _parse_fragment(fragment)
    dummies = [a.GetIdx() for a in mol.GetAtoms() if a.GetAtomicNum() == 0]
    if not dummies:
        raise ValueError("fragment has no attachment point ([*])")
    heavy = [a for a in mol.GetAtoms() if a.GetAtomicNum() > 1]
    n_c = sum(1 for a in heavy if a.GetAtomicNum() == 6)

    def make(typ: str, subst: bool = False) -> SubstituentClass:
        smarts = _canon(mol) if typ == "other" else None
        return SubstituentClass(type=typ, min_c=n_c, max_c=n_c, optionally_substituted=subst, smarts=smarts)

    if len(dummies) >= 2:
        return make("closure")
    if not heavy:
        return make("hydrogen")
    d_atom = mol.GetAtomWithIdx(dummies[0])
    heads = [n for n in d_atom.GetNeighbors() if n.GetAtomicNum() > 1]
    if not heads:
        return make("hydrogen")
    a = heads[0]
    z = a.GetAtomicNum()
    double = mol.GetBondBetweenAtoms(d_atom.GetIdx(), a.GetIdx()).GetBondType() == Chem.BondType.DOUBLE

    if len(heavy) == 1:
        if z in _HALOGENS:
            return make("halo")
        if z == 8:
            return make("oxo") if double else make("hydroxy") if a.GetTotalNumHs() > 0 else make("other")
        if z == 16 and double:
            return make("thioxo")
        if z == 7 and not double and a.GetTotalNumHs() > 0:
            return make("amino")
        if z == 16 and a.GetTotalNumHs() > 0:
            return make("sulfanyl")

    systems = _ring_systems(mol)
    if a.IsInRing():
        system = _system_of(systems, a.GetIdx())
        assert system is not None
        if a.GetIsAromatic():
            arom = [mol.GetAtomWithIdx(i) for i in system if mol.GetAtomWithIdx(i).GetIsAromatic()]
            typ = "heteroaryl" if any(x.GetAtomicNum() != 6 for x in arom) else "aryl"
        else:
            typ = "cycloalkyl" if all(mol.GetAtomWithIdx(i).GetAtomicNum() == 6 for i in system) else "heterocycloalkyl"
        return make(typ, len(heavy) > len(system))

    for typ, query, max_heavy in _FUNCTIONAL:
        if (max_heavy is None or len(heavy) <= max_heavy) and mol.HasSubstructMatch(query):
            return make(typ)

    if z == 8 and not double:
        rest = [x for x in heavy if x.GetIdx() != a.GetIdx()]
        if all(not x.IsInRing() and (x.GetAtomicNum() == 6 or x.GetAtomicNum() in _HALOGENS) for x in rest):
            return make("alkoxy", any(x.GetAtomicNum() in _HALOGENS for x in rest))
    if z == 7 and not double and a.GetTotalNumHs() >= 0:
        nbrs = [n for n in a.GetNeighbors() if n.GetIdx() != d_atom.GetIdx()]
        if all(n.GetAtomicNum() == 6 and not any(
            b.GetBondType() == Chem.BondType.DOUBLE and b.GetOtherAtom(n).GetAtomicNum() in (7, 8, 16)
            for b in n.GetBonds()) for n in nbrs):
            return make("amino")
    if z == 6 and not double:
        has_rings = mol.GetRingInfo().NumRings() > 0
        if not has_rings:
            het = [x for x in heavy if x.GetAtomicNum() not in (6,) and x.GetAtomicNum() not in _HALOGENS]
            halo = [x for x in heavy if x.GetAtomicNum() in _HALOGENS]
            if het:
                return make("heteroalkyl")
            kinds = {b.GetBondType() for b in mol.GetBonds()}
            if Chem.BondType.TRIPLE in kinds:
                return make("alkynyl", bool(halo))
            if Chem.BondType.DOUBLE in kinds:
                return make("alkenyl", bool(halo))
            return make("haloalkyl") if halo else make("alkyl")
        linked = _arylalkyl_type(mol, a, systems, len(heavy))
        if linked is not None:
            typ, subst = linked
            return make(typ, subst)
    return make("other")


def _arylalkyl_type(
    mol: Chem.Mol, head: Chem.Atom, systems: list[set[int]], n_heavy: int
) -> tuple[str, bool] | None:
    """Type of a group attached through an acyclic carbon chain that ends in a ring system."""
    linker: set[int] = set()
    entry: int | None = None
    queue = [head.GetIdx()]
    while queue:
        i = queue.pop(0)
        if i in linker:
            continue
        atom = mol.GetAtomWithIdx(i)
        if atom.GetAtomicNum() != 6 or atom.IsInRing():
            continue
        linker.add(i)
        for n in atom.GetNeighbors():
            if n.GetAtomicNum() == 0:
                continue
            if n.IsInRing():
                if entry is None:
                    entry = n.GetIdx()
            else:
                queue.append(n.GetIdx())
    if entry is None:
        return None
    system = _system_of(systems, entry)
    assert system is not None
    ring_atoms = [mol.GetAtomWithIdx(i) for i in system]
    if mol.GetAtomWithIdx(entry).GetIsAromatic():
        arom = [x for x in ring_atoms if x.GetIsAromatic()]
        typ = "heteroarylalkyl" if any(x.GetAtomicNum() != 6 for x in arom) else "arylalkyl"
    else:
        typ = "cycloalkylalkyl" if all(x.GetAtomicNum() == 6 for x in ring_atoms) else "heterocycloalkylalkyl"
    return typ, n_heavy > len(linker) + len(system)


# =============================================================================== decomposition
def _rgd_params(*, only_at_rgroups: bool) -> rgd.RGroupDecompositionParameters:
    p = rgd.RGroupDecompositionParameters()
    p.onlyMatchAtRGroups = only_at_rgroups
    p.removeHydrogensPostMatch = True
    p.removeAllHydrogenRGroups = False
    p.removeAllHydrogenRGroupsAndLabels = False
    return p


def _norm_fragment(smiles: str) -> str:
    """Canonical non-isomeric SMILES of an RGD fragment (attachment maps are kept)."""
    m = _smiles_keep_h(smiles)
    if m is None:
        return smiles
    return Chem.MolToSmiles(m, isomericSmiles=False)


def _closure_ring_size(frag: Chem.Mol, core_query: Chem.Mol, attach: dict[int, int]) -> int | None:
    dummies = [a for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummies) != 2:
        return None
    heads = [d.GetNeighbors()[0].GetIdx() for d in dummies]
    maps = [d.GetAtomMapNum() for d in dummies]
    if any(m not in attach for m in maps):
        return None
    in_group = len(Chem.GetShortestPath(frag, heads[0], heads[1]))
    in_core = len(Chem.GetShortestPath(core_query, attach[maps[0]], attach[maps[1]]))
    return in_group + in_core


def decompose(
    mols: Sequence[Chem.Mol | None],
    core: str | CoreResult | None = None,
    ids: Sequence[str] | None = None,
    *,
    canonical_tautomer: bool = True,
    timeout: int = 30,
) -> DecompositionResult:
    """Standardize ``mols``, find (or take) the core and run RGroupDecomposition.

    ``core``: None = search the MCS, a :class:`CoreResult`, or a SMARTS string without attachment points.
    Each row maps every position ``R<n>`` to a fragment SMILES such as ``'C[*:1]'``; a position
    without substituent is reported as ``'[H][*:n]'``. Molecules that lack the core (or fail
    standardization) are listed in ``unmatched`` with warning/error issues; nothing is raised for them.
    Ring closures (one fragment with two attachment points) are collected in ``closures``.
    """
    std, names, issues = prepare_series(mols, ids, canonical_tautomer=canonical_tautomer)
    valid = [(i, m) for i, m in enumerate(std) if m is not None]
    unmatched = [names[i] for i, m in enumerate(std) if m is None]
    empty = DecompositionResult("", "", [], [], unmatched, {}, issues)
    if isinstance(core, CoreResult):
        core_smarts = core.smarts
    elif core is None:
        if len(valid) < 2:
            issues.append(_issue("error", "TOO_FEW_MOLECULES", "need at least two valid molecules to find a core"))
            return empty
        found = find_common_core([m for _, m in valid], timeout=timeout)
        if found.canceled:
            issues.append(_issue("warning", "CORE_SEARCH_TIMEOUT", "MCS timed out; core may be smaller than optimal"))
        core_smarts = found.smarts
    else:
        core_smarts = core
    query = Chem.MolFromSmarts(core_smarts) if core_smarts else None
    if query is None or query.GetNumAtoms() == 0:
        issues.append(_issue("error", "NO_COMMON_CORE", "no usable common core was found"))
        empty.unmatched = list(names)
        return empty
    if query.GetNumAtoms() < 5:
        issues.append(_issue("warning", "CORE_TOO_SMALL", f"common core has only {query.GetNumAtoms()} atoms"))

    d = rgd.RGroupDecomposition(query, _rgd_params(only_at_rgroups=False))
    row_owner: list[int] = []
    for i, m in valid:
        if d.Add(m) < 0:
            unmatched.append(names[i])
            issues.append(_issue("warning", "CORE_NOT_FOUND", "molecule does not contain the core", names[i]))
        else:
            row_owner.append(i)
    if not row_owner or not d.Process():
        issues.append(_issue("error", "RGD_FAILED", "R-group decomposition produced no result"))
        empty.unmatched = list(names)
        return empty
    rows = d.GetRGroupsAsRows(asSmiles=True)
    labelled_core = d.GetRGroupsAsRows(asSmiles=False)[0]["Core"]  # as Mol: its SMILES need not re-parse
    core_with_points, attach = _attach_points(query, labelled_core)
    labels = sorted({k for r in rows for k in r if k != "Core"}, key=lambda s: int(s[1:]))

    out_rows: list[CompoundDecomposition] = []
    closures: dict[tuple[str, ...], set[int]] = {}
    for idx, row in zip(row_owner, rows):
        groups = {k: _norm_fragment(v) for k, v in row.items() if k != "Core"}
        for lab in labels:  # defensive: RGD may drop an all-H column
            groups.setdefault(lab, f"[H][*:{lab[1:]}]")
        classes = {k: classify_group(v) for k, v in groups.items()}
        for k, v in groups.items():
            if classes[k].type == "closure":
                frag = _smiles_keep_h(v)
                key = tuple(sorted(f"R{a.GetAtomMapNum()}" for a in frag.GetAtoms() if a.GetAtomicNum() == 0))
                size = _closure_ring_size(frag, query, attach)
                closures.setdefault(key, set())
                if size is not None:
                    closures[key].add(size)
        out_rows.append(
            CompoundDecomposition(idx, names[idx], Chem.MolToSmiles(std[idx]), groups, classes)  # type: ignore[arg-type]
        )
    return DecompositionResult(
        core_query_smarts=core_smarts,
        core_smarts=core_with_points,
        positions=labels,
        rows=out_rows,
        unmatched=unmatched,
        closures=closures,
        issues=issues,
    )


# =============================================================================== spec building
def _merge_classes(classes: Sequence[SubstituentClass]) -> list[SubstituentClass]:
    """Merge concrete group classes of one variable into allowed classes (min/max carbon, flag = any)."""
    merged: dict[tuple[str, str | None], SubstituentClass] = {}
    for c in classes:
        typ = "literal" if c.type == "other" else c.type
        key = (typ, c.smarts if typ == "literal" else None)
        cur = merged.get(key)
        if cur is None:
            merged[key] = SubstituentClass(type=typ, min_c=c.min_c, max_c=c.max_c,
                                           optionally_substituted=c.optionally_substituted, smarts=key[1])
        else:
            cur.min_c = min(cur.min_c, c.min_c)
            cur.max_c = max(cur.max_c or 0, c.max_c or 0)
            cur.optionally_substituted = cur.optionally_substituted or c.optionally_substituted
    order = {"hydrogen": 0, "halo": 1}
    return sorted(merged.values(), key=lambda c: (order.get(c.type, 2), c.type, c.min_c, c.smarts or ""))


def build_spec(decomp: DecompositionResult) -> MarkushSpec:
    """MarkushSpec from a decomposition: one variable per R position with the merged classes of all
    observed groups (hydrogen included), ring closures, and a glossary generated from the classes.
    A variable whose groups all attach through ring atoms gets ``kind='ring'``."""
    variables: dict[str, Variable] = {}
    for pos in decomp.positions:
        observed = [r.classes[pos] for r in decomp.rows if r.classes[pos].type != "closure"]
        allowed = _merge_classes(observed)
        ring_only = bool(allowed) and all(c.type in _RING_TYPES for c in allowed)
        variables[pos] = Variable(
            name=pos,
            kind="ring" if ring_only else "substituent",
            allowed=allowed,
            position=int(pos[1:]),
        )
    closures = [
        Closure(variables=list(key), ring_sizes=sorted(sizes),
                description=f"{' and '.join(key)} together form a ring")
        for key, sizes in sorted(decomp.closures.items())
    ]
    glossary = {n: "; ".join(c.label for c in v.allowed) for n, v in variables.items()}
    return MarkushSpec(core_smarts=decomp.core_smarts, variables=variables, closures=closures, glossary=glossary)


def build_markush(
    mols: Sequence[Chem.Mol | None],
    ids: Sequence[str] | None = None,
    *,
    canonical_tautomer: bool = True,
    timeout: int = 30,
) -> MarkushResult:
    """Convenience: standardize -> common core -> decomposition -> spec in one call.

    Raises ValueError if fewer than two valid molecules remain (nothing to build a core from)."""
    std, names, pre = prepare_series(mols, ids, canonical_tautomer=canonical_tautomer)
    valid = [m for m in std if m is not None]
    if len(valid) < 2:
        raise ValueError("at least two valid molecules are required")
    core = find_common_core(valid, timeout=timeout)
    dec = decompose(std, core, names, canonical_tautomer=False)  # already standardized above
    issues = pre + [i for i in dec.issues if i not in pre]
    if core.canceled:
        issues.append(_issue("warning", "CORE_SEARCH_TIMEOUT", "MCS timed out; core may be smaller than optimal"))
    dec.issues = issues
    return MarkushResult(build_spec(dec), dec, core, issues)


# =============================================================================== coverage check
def _same_literal(group: Chem.Mol, smarts: str) -> bool:
    ref = Chem.MolFromSmiles(smarts)
    if ref is not None:
        return _canon(group) == _canon(ref)
    q = Chem.MolFromSmarts(smarts)
    return q is not None and group.HasSubstructMatch(q)


def _class_accepts(allowed: SubstituentClass, group: SubstituentClass, mol: Chem.Mol) -> bool:
    if allowed.type in ("literal", "other"):
        return bool(allowed.smarts) and _same_literal(mol, allowed.smarts)
    type_ok = group.type == allowed.type or (
        allowed.optionally_substituted and group.type in _SUBSUMES.get(allowed.type, frozenset())
    )
    if not type_ok:
        return False
    if group.min_c < allowed.min_c or (allowed.max_c is not None and group.max_c is not None and group.max_c > allowed.max_c):
        return False
    if group.optionally_substituted and not allowed.optionally_substituted:
        return False
    if allowed.smarts:
        q = Chem.MolFromSmarts(allowed.smarts)
        if q is None or not mol.HasSubstructMatch(q):
            return False
    return True


def _why_not(group: SubstituentClass, allowed: Sequence[SubstituentClass]) -> str:
    same = [a for a in allowed if a.type == group.type or group.type in _SUBSUMES.get(a.type, frozenset())]
    if not same:
        return "class not allowed"
    a = same[0]
    if group.min_c < a.min_c or (a.max_c is not None and (group.max_c or 0) > a.max_c):
        return f"size C{group.min_c} outside the allowed range of {a.label}"
    if group.optionally_substituted and not a.optionally_substituted:
        return f"group is substituted but {a.label} is not optionally substituted"
    return f"does not satisfy the SMARTS of {a.label}"


def _substituent_smiles(mol: Chem.Mol, core_atom: int, nbr: int) -> str:
    bond = mol.GetBondBetweenAtoms(core_atom, nbr)
    cut = Chem.FragmentOnBonds(mol, [bond.GetIdx()], addDummies=True, dummyLabels=[(0, 0)])
    for atoms in Chem.GetMolFrags(cut, asMols=False, sanitizeFrags=False):
        if nbr in atoms:
            return Chem.MolFragmentToSmiles(cut, atomsToUse=list(atoms), isomericSmiles=False)
    return mol.GetAtomWithIdx(nbr).GetSymbol()


def _explain_no_match(core: Chem.Mol, mol: Chem.Mol) -> str:
    plain, attach_idx = _strip_attachments(core)
    matches = mol.GetSubstructMatches(plain, uniquify=False, maxMatches=2000)
    if not matches:
        return "core not found: the molecule does not contain the common core of the specification"
    best: list[tuple[int, str]] | None = None
    for match in matches:
        inside = set(match)
        extras = []
        for p_idx, m_idx in enumerate(match):
            if p_idx in attach_idx:
                continue
            for nbr in mol.GetAtomWithIdx(m_idx).GetNeighbors():
                if nbr.GetIdx() not in inside:
                    extras.append((p_idx, _substituent_smiles(mol, m_idx, nbr.GetIdx())))
        if best is None or len(extras) < len(best):
            best = extras
    if not best:
        return "molecule could not be decomposed on the core (ambiguous core match)"
    parts = []
    for p_idx, frag in best:
        try:
            label = classify_group(frag).label
        except ValueError:
            label = "group"
        parts.append(f"extra group {frag} ({label}) on core atom {p_idx} which has no variable")
    return "no variable at this core position: " + "; ".join(parts)


def _label_of(spec: MarkushSpec, key: str) -> str | None:
    """Spec variable name for an RGD label 'R<n>' (via Variable.position, else by name)."""
    n = int(key[1:])
    for name, var in spec.variables.items():
        if var.position == n or (var.position is None and name == key):
            return name
    return None


def covers(spec: MarkushSpec, mol: Chem.Mol, ref: str = "") -> tuple[bool, list[str]]:
    """Does ``spec`` cover ``mol``? Returns ``(ok, reasons)``; ``reasons`` is empty when ok.

    The molecule is standardized (salts, canonical tautomer, stereo ignored), decomposed on
    ``spec.core_smarts`` (a group at a core position without variable makes the match fail) and each
    R-group is checked against the allowed classes of its variable. Each reason starts with the
    failing variable (``'R2: group Cl[*:2] (halo) ...'``). Variables of kind ``atom``/``index`` are not
    checked (see :func:`validate_spec`). Never raises for bad input; it returns ``(False, [reason])``.
    """
    std, issues = standardize_mol(mol, ref)
    if std is None:
        return False, ["molecule could not be standardized: " + "; ".join(i.message for i in issues)]
    core = Chem.MolFromSmarts(spec.core_smarts)
    if core is None or core.GetNumAtoms() == 0:
        return False, [f"core_smarts is not valid SMARTS: {spec.core_smarts!r}"]
    d = rgd.RGroupDecomposition(core, _rgd_params(only_at_rgroups=True))
    if d.Add(std) < 0:
        return False, [_explain_no_match(core, std)]
    if not d.Process():
        return False, ["R-group decomposition failed"]
    row = d.GetRGroupsAsRows(asSmiles=True)[0]
    # RGD picks one of the symmetry-equivalent core matches (e.g. the two meta positions of a phenyl),
    # so try every relabelling given by a core automorphism and accept if any one fits.
    first: list[str] | None = None
    for perm in _attachment_symmetries(core, row):
        reasons = _check_row(spec, {perm.get(k, k): v for k, v in row.items()})
        if not reasons:
            return True, []
        first = first if first is not None else reasons
    return False, first or []


def _attachment_symmetries(core: Chem.Mol, row: dict[str, str]) -> list[dict[str, str]]:
    """Relabellings 'R<n>' -> 'R<m>' of attachment points induced by automorphisms of the core (identity first).

    shortcut: rows with ring closures (a group carrying two labels) only get the identity.
    """
    ident: dict[str, str] = {}
    if any(str(v).count("[*:") > 1 for k, v in row.items() if k != "Core"):
        return [ident]
    att = {a.GetAtomMapNum(): a.GetNeighbors()[0].GetIdx() for a in core.GetAtoms()
           if a.GetAtomicNum() == 0 and a.GetAtomMapNum() and a.GetDegree() == 1}
    if len(att) < 2:
        return [ident]
    dummies = sorted((a.GetIdx() for a in core.GetAtoms() if a.GetAtomicNum() == 0), reverse=True)
    rw = Chem.RWMol(core)
    for i in dummies:
        rw.RemoveAtom(i)
    bare = rw.GetMol()
    old_to_new = {}
    j = 0
    for a in core.GetAtoms():
        if a.GetAtomicNum() != 0:
            old_to_new[a.GetIdx()] = j
            j += 1
    pos = {n: old_to_new[i] for n, i in att.items() if i in old_to_new}
    by_atom: dict[int, list[int]] = {}
    for n, i in pos.items():
        by_atom.setdefault(i, []).append(n)
    if any(len(v) > 1 for v in by_atom.values()):  # two labels on one atom: ambiguous, keep identity
        return [ident]
    try:
        autos = bare.GetSubstructMatches(bare, uniquify=False, useQueryQueryMatches=True, maxMatches=1000)
    except Exception:  # noqa: BLE001 - symmetry is an optimisation; fall back to the RGD labelling
        return [ident]
    perms, seen = [ident], {()}
    for m in autos:
        perm = {}
        for n, i in pos.items():
            tgt = by_atom.get(m[i])
            if tgt is None:
                perm = None
                break
            perm[f"R{n}"] = f"R{tgt[0]}"
        if perm is None:
            continue
        key = tuple(sorted((k, v) for k, v in perm.items() if k != v))
        if key not in seen:
            seen.add(key)
            perms.append(perm)
    return perms


def _check_row(spec: MarkushSpec, row: dict[str, str]) -> list[str]:
    reasons: list[str] = []
    seen_closures: set[tuple[str, ...]] = set()
    present: set[str] = set()
    for key in sorted((k for k in row if k != "Core"), key=lambda s: int(s[1:])):
        name = _label_of(spec, key)
        frag = _norm_fragment(row[key])
        if name is None:
            reasons.append(f"{key}: group {frag} found at an attachment point that has no variable in the specification")
            continue
        present.add(name)
        try:
            group_cls = classify_group(frag)
        except ValueError as exc:
            reasons.append(f"{name}: group {frag} cannot be classified ({exc})")
            continue
        if group_cls.type == "closure":
            _check_closure(spec, frag, seen_closures, reasons)
            continue
        var = spec.variables[name]
        if var.kind in ("atom", "index"):
            continue
        gmol = _smiles_keep_h(frag)
        if not any(_class_accepts(a, group_cls, gmol) for a in var.allowed):
            allowed = "; ".join(a.label for a in var.allowed) or "none"
            reasons.append(
                f"{name}: group {frag} ({group_cls.label}) is not allowed: "
                f"{_why_not(group_cls, var.allowed)}; allowed: {allowed}"
            )
    for name, var in spec.variables.items():  # defensive: a position RGD dropped is hydrogen
        if name not in present and var.kind not in ("atom", "index"):
            if not any(a.type == "hydrogen" for a in var.allowed):
                reasons.append(f"{name}: hydrogen is not allowed")
    return reasons


def _check_closure(spec: MarkushSpec, frag: str, seen: set[tuple[str, ...]], reasons: list[str]) -> None:
    m = _smiles_keep_h(frag)
    names = sorted(
        n for n in (_label_of(spec, f"R{a.GetAtomMapNum()}") for a in m.GetAtoms() if a.GetAtomicNum() == 0) if n
    )
    key = tuple(names)
    if key in seen:
        return
    seen.add(key)
    clo = next((c for c in spec.closures if sorted(c.variables) == names), None)
    if clo is None:
        reasons.append(f"{' and '.join(names)}: group {frag} closes a ring between these variables, which the specification does not allow")
        return
    if clo.ring_sizes:
        core = Chem.MolFromSmarts(spec.core_smarts)
        plain, _ = _strip_attachments(core)
        attach = {a.GetAtomMapNum(): a.GetNeighbors()[0].GetIdx() for a in core.GetAtoms() if a.GetAtomicNum() == 0}
        # indices in the unstripped core are valid for the path length, as dummies are leaves
        size = _closure_ring_size(m, core, attach)
        if size is not None and size not in clo.ring_sizes:
            reasons.append(
                f"{' and '.join(names)}: ring formed by group {frag} has {size} members; allowed ring sizes {clo.ring_sizes}"
            )


# =============================================================================== spec validation / conversion
def validate_spec(spec: MarkushSpec) -> list[ValidationIssue]:
    """Findings about a specification (never raises): invalid SMARTS (error), attachment points without
    variable or variables without attachment point (warning), kinds that :func:`covers` does not
    check (info), empty allowed lists (warning)."""
    issues: list[ValidationIssue] = []
    core = Chem.MolFromSmarts(spec.core_smarts)
    if core is None:
        issues.append(_issue("error", "CORE_SMARTS_INVALID", f"invalid core SMARTS {spec.core_smarts!r}"))
    else:
        maps = {a.GetAtomMapNum() for a in core.GetAtoms() if a.GetAtomicNum() == 0 and a.GetAtomMapNum()}
        positions = {v.position for v in spec.variables.values() if v.position is not None}
        for n in sorted(maps - positions):
            issues.append(_issue("warning", "ATTACHMENT_WITHOUT_VARIABLE", f"attachment point [*:{n}] has no variable"))
        for v in spec.variables.values():
            if v.kind in ("substituent", "ring") and v.position is not None and v.position not in maps:
                issues.append(_issue("warning", "VARIABLE_WITHOUT_ATTACHMENT", f"{v.name} has no attachment point in the core", v.name))
    for v in spec.variables.values():
        if v.kind in ("atom", "index"):
            issues.append(_issue("info", "VARIABLE_KIND_NOT_CHECKED", f"{v.name} (kind={v.kind}) is not checked by covers()", v.name))
        elif not v.allowed:
            issues.append(_issue("warning", "NO_ALLOWED_CLASSES", f"{v.name} has no allowed classes", v.name))
        for c in v.allowed:
            if c.smarts and Chem.MolFromSmarts(c.smarts) is None:
                issues.append(_issue("error", "CLASS_SMARTS_INVALID", f"{v.name}: invalid SMARTS {c.smarts!r}", v.name))
    return issues


def to_models_spec(spec: MarkushSpec) -> pg_models.MarkushSpec:
    """Convert to the shared ``patentgen.models.MarkushSpec`` (flat variables/classes/ring_closures).

    Lossy: class size ranges and flags go into the class name/description text only; classes without
    SMARTS get an empty SMARTS; variable kind and position are not representable there.
    """
    classes: dict[str, pg_models.SubstituentClass] = {}
    variables: list[pg_models.Variable] = []
    for v in spec.variables.values():
        names = []
        for c in v.allowed:
            classes.setdefault(
                c.label,
                pg_models.SubstituentClass(name=c.label, smarts=c.smarts or "", description=f"type={c.type}"),
            )
            names.append(c.label)
        variables.append(pg_models.Variable(name=v.name, classes=names, description=spec.glossary.get(v.name)))
    closures = [
        pg_models.RingClosureRule(variables=c.variables, ring_sizes=c.ring_sizes, description=c.description)
        for c in spec.closures
    ]
    return pg_models.MarkushSpec(
        core_smarts=spec.core_smarts, variables=variables, classes=list(classes.values()), ring_closures=closures
    )
