"""K1 part 2: sample molecules from the space a :class:`MarkushSpec` covers.

``sample_space(spec, n, seed)`` attaches one fragment per variable to the core with ``Chem.molzip``,
sanitizes the product and deduplicates by InChIKey. Sampling is uniform over the per-variable fragment
lists (see :mod:`patentgen.scope.fragments`), which makes two variants comparable but is not a chemically
weighted enumeration of the space.
"""
from __future__ import annotations

import random
from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field

from rdkit import Chem

from patentgen.markush import core as mk
from patentgen.models import ValidationIssue
from patentgen.scope import fragments as frg


@dataclass
class SampleResult:
    molecules: list[Chem.Mol] = field(default_factory=list)
    smiles: list[str] = field(default_factory=list)
    n_attempts: int = 0
    n_failed: int = 0  # attachment or sanitization failures
    choices: dict[str, int] = field(default_factory=dict)  # variable -> number of fragments it was sampled from
    issues: list[ValidationIssue] = field(default_factory=list)

    def __len__(self) -> int:
        return len(self.molecules)


def _core_mol(spec: mk.MarkushSpec) -> Chem.Mol | None:
    """Core as a molecule with ``[*:n]`` attachment points, built from the SMARTS of the spec.

    The MCS SMARTS carries ring flags and bond orders, so it is converted via SMILES of the query match
    rather than used directly; a core that cannot be converted makes sampling impossible.
    """
    q = Chem.MolFromSmarts(spec.core_smarts)
    if q is None:
        return None
    smiles = Chem.MolToSmiles(q)
    core = Chem.MolFromSmiles(smiles, sanitize=False)
    if core is None:
        return None
    try:
        Chem.SanitizeMol(core)
    except Exception:  # noqa: BLE001 - an aromatic MCS core sometimes needs the Hs left alone
        try:
            core.UpdatePropertyCache(strict=False)
            Chem.SanitizeMol(core, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:  # noqa: BLE001
            return None
    return core


def fragment_choices(spec: mk.MarkushSpec, observed: Mapping[str, Sequence[str]] | None = None,
                     ) -> tuple[dict[int, list[str]], list[ValidationIssue]]:
    """``{attachment point: fragments}`` the spec allows, plus issues for variables with nothing to sample.

    ``observed`` adds the groups seen in the examples (``{variable: ['*C(=O)N(C)C', ...]}``). They belong to the
    space by construction and keep large groups samplable, which the generic library cannot cover.
    """
    issues: list[ValidationIssue] = []
    out: dict[int, list[str]] = {}
    for name, var in spec.variables.items():
        if var.position is None or var.kind in ("atom", "index"):
            continue
        frags: list[str] = []
        for cls in var.allowed:
            frags += [f for f in frg.fragments_for(cls) if f not in frags]
        frags += [f for f in (observed or {}).get(name, ()) if f and f not in frags]
        if not frags:
            issues.append(ValidationIssue(severity="warning", code="NO_FRAGMENTS", refs=[name],
                                          message=f"{name}: no library fragment matches the allowed classes"))
            frags = ["*[H]"]
        out[var.position] = frags
    return out, issues


def observed_groups(table) -> dict[str, list[str]]:
    """``{variable: observed groups as '*...' SMILES}`` from a :class:`markush.variants.RGroupTable`."""
    out: dict[str, list[str]] = {}
    for pos in table.positions:
        seen: list[str] = []
        for value in table.frame[pos]:
            frag = str(value).replace(f"[*:{pos[1:]}]", "*").replace("[*:1]", "*")
            if frag.startswith("[H]"):
                frag = "*[H]"
            if frag not in seen:
                seen.append(frag)
        out[pos] = seen
    return out


def sample_space(spec: mk.MarkushSpec, n: int = 3000, seed: int = 0, *, max_attempts: int | None = None,
                 observed: Mapping[str, Sequence[str]] | None = None, keep_mols: bool = True) -> SampleResult:
    """Up to ``n`` distinct molecules from the space of ``spec`` (deterministic for a fixed ``seed``).

    ``observed`` (see :func:`observed_groups`) adds the groups of the examples to the sampling vocabulary."""
    res = SampleResult()
    core = _core_mol(spec)
    if core is None:
        res.issues.append(ValidationIssue(severity="error", code="CORE_NOT_SAMPLABLE",
                                          message=f"core cannot be turned into a molecule: {spec.core_smarts!r}"))
        return res
    choices, issues = fragment_choices(spec, observed)
    res.issues += issues
    res.choices = {f"R{p}": len(v) for p, v in choices.items()}
    if not choices:
        return res
    rng = random.Random(seed)
    limit = max_attempts if max_attempts is not None else max(n * 6, 200)
    seen: set[str] = set()
    for _ in range(limit):
        if len(res.molecules) >= n:
            break
        res.n_attempts += 1
        picked = {p: rng.choice(v) for p, v in choices.items()}
        mol = _assemble(core, picked)
        if mol is None:
            res.n_failed += 1
            continue
        try:
            key = Chem.MolToInchiKey(mol)
        except Exception:  # noqa: BLE001 - InChI can fail on odd valences; fall back to canonical SMILES
            key = Chem.MolToSmiles(mol)
        if not key or key in seen:
            continue
        seen.add(key)
        res.smiles.append(Chem.MolToSmiles(mol))
        if keep_mols:
            res.molecules.append(mol)
        else:
            res.molecules.append(mol)
    return res


def _assemble(core: Chem.Mol, picked: dict[int, str]) -> Chem.Mol | None:
    """Zip one fragment per attachment point onto the core; ``None`` if the product is not a valid molecule."""
    parts = [core]
    for pos, frag in picked.items():
        if frag == "*[H]":  # hydrogen: cap the attachment point by zipping a plain [H]
            frag = "[H]*"
        m = frg.as_mol(frag, pos)
        if m is None:
            return None
        parts.append(m)
    try:
        combined = parts[0]
        for m in parts[1:]:
            combined = Chem.CombineMols(combined, m)
        zipped = Chem.molzip(combined)
        if zipped is None:
            return None
        zipped = Chem.RemoveHs(zipped)
        Chem.SanitizeMol(zipped)
    except Exception:  # noqa: BLE001 - invalid valences and leftover attachment points land here
        return None
    if any(a.GetAtomicNum() == 0 for a in zipped.GetAtoms()):
        return None
    return zipped
