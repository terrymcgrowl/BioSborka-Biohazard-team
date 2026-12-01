"""K9 offline Novelty Radar: are the scaffolds of the examples already known in the patent literature?

Uses `chembl_gen_check <https://github.com/eloyfelix/chembl_gen_check>`_ (MIT, Eloy Felix): Bloom filters
built from SureChEMBL (chemical structures extracted from patents) and ChEMBL (literature). For each example
compound it checks whether its Murcko scaffold, its generic skeleton and all its ring systems already occur
in that database, and counts RDKit/ChEMBL structural alerts.

A Bloom filter answers "present" with a small false-positive rate and "absent" with certainty, so a hit means
"this scaffold most likely appears in patents", never "this compound is patented". It is a drafting hint for
where to look for prior art; it is not a patent search and not a novelty opinion. Offline: the filters ship
with the package, nothing is queried over the network. Without the package the check reports 'unavailable'
and the run continues.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Mapping, Sequence

__all__ = ["DISCLAIMER", "NoveltyHit", "NoveltyReport", "check_novelty", "to_markdown"]

DISCLAIMER = ("Offline Bloom-filter lookup of scaffolds in SureChEMBL/ChEMBL (chembl_gen_check, MIT). "
              "A hit means the scaffold most likely already appears in that database; it is a hint for a "
              "prior-art search, not a patent search, not a novelty or patentability opinion.")


@dataclass
class NoveltyHit:
    compound_id: str
    scaffold_known: bool       # Murcko scaffold found in the database
    skeleton_known: bool       # generic (graph) skeleton found
    ring_systems_known: bool   # every ring system found
    structural_alerts: int     # ChEMBL structural alerts (RDKit FilterCatalog)


@dataclass
class NoveltyReport:
    database: str
    hits: list[NoveltyHit] = field(default_factory=list)
    status: str = "ok"          # 'ok' | 'unavailable'
    reason: str | None = None

    @property
    def n_scaffold_known(self) -> int:
        return sum(h.scaffold_known for h in self.hits)

    def summary(self) -> dict[str, object]:
        return {"database": self.database, "status": self.status, "n": len(self.hits),
                "scaffold_known": self.n_scaffold_known,
                "skeleton_known": sum(h.skeleton_known for h in self.hits),
                "with_alerts": sum(h.structural_alerts > 0 for h in self.hits)}


def check_novelty(smiles: Mapping[str, str], *, database: str = "surechembl") -> NoveltyReport:
    """Never raises: a missing package or a bad structure is reported, not thrown."""
    rep = NoveltyReport(database=database)
    try:
        from chembl_gen_check import Checker
    except ImportError as e:
        rep.status, rep.reason = "unavailable", f"chembl_gen_check is not installed ({e})"
        return rep
    try:
        checker = Checker(database)
    except Exception as e:  # noqa: BLE001 - unknown database name, missing filter files
        rep.status, rep.reason = "unavailable", f"{type(e).__name__}: {e}"
        return rep
    for cid, smi in smiles.items():
        try:
            checker.load_smiles(smi)
            rep.hits.append(NoveltyHit(cid, bool(checker.check_scaffold()), bool(checker.check_skeleton()),
                                       bool(checker.check_ring_systems()), int(checker.check_structural_alerts())))
        except Exception:  # noqa: BLE001 - one unusable structure must not stop the report
            continue
    return rep


def to_markdown(rep: NoveltyReport, numbers: Mapping[str, int] | None = None,
                order: Sequence[str] | None = None) -> str:
    """Markdown section; `numbers` maps compound id -> patent number for display."""
    out = [f"## Novelty radar ({rep.database}, offline)", "", DISCLAIMER, ""]
    if rep.status != "ok":
        out += [f"Not run: {rep.reason}.", ""]
        return "\n".join(out)
    s = rep.summary()
    out += [f"{s['scaffold_known']} of {s['n']} example compounds have a scaffold already present in "
            f"{rep.database}; {s['skeleton_known']} share its generic skeleton; "
            f"{s['with_alerts']} carry structural alerts.", "",
            "| compound | scaffold known | skeleton known | ring systems known | alerts |",
            "|---|---|---|---|---|"]
    ids = list(order) if order else [h.compound_id for h in rep.hits]
    by = {h.compound_id: h for h in rep.hits}
    yn = {True: "yes", False: "no"}
    for cid in ids:
        h = by.get(cid)
        if h is None:
            continue
        label = str((numbers or {}).get(cid, cid))
        out.append(f"| {label} | {yn[h.scaffold_known]} | {yn[h.skeleton_known]} | "
                   f"{yn[h.ring_systems_known]} | {h.structural_alerts} |")
    out.append("")
    return "\n".join(out)
