"""Build patentgen test sets from real, published bioactivity data (no synthetic numbers).

    python tools/build_real_sets.py --src <dir with MoleculeACE csv files> --out data [--n 24]

Source: the MIT-licensed MoleculeACE benchmark (molML/MoleculeACE,
MoleculeACE/Data/benchmark_data/<CHEMBLxxxx>_<Ki|EC50|IC50>.csv), which redistributes curated ChEMBL
activity data. Every structure and every activity value is copied as published; this script only
picks a congeneric series and writes it in the folder layout the pipeline reads.

For each source file it writes data/set<NN>_chembl<target>_<type>/{clean,messy}/ with
inputs/structures.sdf, inputs/activity.csv, inputs/bio_protocols/assay_source.txt and the gold file
activity_reference.csv (code, source_smiles_index, ic50_nM, smiles) - the same layout as
data/set02_chembl3638592, so tools/benchmark.py scores it without changes.

Series choice: the largest Bemis-Murcko scaffold group whose compounds the Markush builder can
actually decompose and cover, same rule as data/set02_chembl3638592/build.py. A scaffold group that
makes the decomposition fail is skipped and reported - that failure is a patentgen finding, not
something to ship inside a test set.
"""
from __future__ import annotations

import argparse
import csv
import random
import re
from pathlib import Path

from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

from patentgen.markush.core import build_markush, covers

RDLogger.DisableLog("rdApp.*")


def read_source(path: Path) -> list[tuple[str, float]]:
    """(smiles, value in nM) from a MoleculeACE benchmark csv, as published."""
    rows = []
    for i, r in enumerate(csv.DictReader(path.open())):
        smi = r.get("smiles")
        raw = r.get("exp_mean [nM]") or r.get("exp_mean")
        if not smi or not raw:
            continue
        try:
            rows.append((smi, float(raw)))
        except ValueError:
            continue
    return rows


def pick_series(rows: list[tuple[str, float]], n: int) -> list[tuple[str, int, float]]:
    """Largest congeneric series the Markush builder covers: [(smiles, source row index, value)]."""
    by_scaf: dict[str, list[tuple[str, int, float]]] = {}
    for idx, (smi, v) in enumerate(rows):
        m = Chem.MolFromSmiles(smi)
        if m is None:
            continue
        try:
            scaf = Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m))
        except Exception:  # noqa: BLE001 - an unparsable scaffold only drops this molecule
            continue
        by_scaf.setdefault(scaf, []).append((smi, idx, v))

    for scaf, group in sorted(by_scaf.items(), key=lambda kv: -len(kv[1])):
        if len(group) < n:
            continue
        group.sort(key=lambda t: t[2])
        pool = group[:: max(1, len(group) // (2 * n))]
        try:
            res = build_markush([Chem.MolFromSmiles(x[0]) for x in pool], [str(x[1]) for x in pool])
            ok = [t for t in pool if covers(res.spec, Chem.MolFromSmiles(t[0]))[0]]
        except Exception as e:  # noqa: BLE001 - any RDKit/decomposition failure
            print(f"  skip scaffold with {len(group)} compounds: {type(e).__name__}: {e}")
            continue
        print(f"  scaffold with {len(group)} compounds: pool={len(pool)} covered={len(ok)}")
        if len(ok) < n:
            continue
        cand, rest = ok[: n], ok[n:]
        good = cand
        for _ in range(4):  # the core of a subset can be wider than the core of the pool
            r2 = build_markush([Chem.MolFromSmiles(x[0]) for x in cand], [str(x[1]) for x in cand])
            good = [t for t in cand if covers(r2.spec, Chem.MolFromSmiles(t[0]))[0]]
            if len(good) == len(cand):
                break
            take = len(cand) - len(good)
            cand, rest = good + rest[:take], rest[take:]
        print(f"  final series: {len(cand)} compounds, Markush covers {len(good)}")
        return sorted(cand, key=lambda t: t[2])
    return []


PROTOCOL = """{label} assay

The activity values in this folder are not measured here: they are copied verbatim from the curated
public ChEMBL data for target {target} redistributed in the MIT-licensed repository molML/MoleculeACE
(MoleculeACE/Data/benchmark_data/{source}). {kind} is reported in nM as published.
Structures are the published SMILES; the CMP-xxx codes were assigned when this test set was built,
and the row index in the source file is kept in the SDF property 'source_row'.
No synthesis procedures are included, because the source data contains none.
"""


def write_set(out: Path, picked: list[tuple[str, int, float]], target: str, kind: str, source: str) -> None:
    label = f"{target} {kind}"
    for mode in ("clean", "messy"):
        d = out / mode / "inputs"
        (d / "bio_protocols").mkdir(parents=True, exist_ok=True)
        w = Chem.SDWriter(str(d / "structures.sdf"))
        for i, (smi, idx, _) in enumerate(picked, 1):
            m = Chem.MolFromSmiles(smi)
            m.SetProp("_Name", f"CMP-{i:03d}")
            m.SetProp("source_row", str(idx))
            w.write(m)
        w.close()

        table = d / ("activity.csv" if mode == "clean" else "activity_table.csv")
        with table.open("w", newline="") as f:
            c = csv.writer(f)
            if mode == "clean":
                c.writerow(["Compound", f"{label} (nM)"])
                for i, (_, _, v) in enumerate(picked, 1):
                    c.writerow([f"CMP-{i:03d}", f"{v:g}"])
            else:
                rnd = random.Random(1)
                c.writerow([f"Table 1. Enzymatic activity ({label}, data from ChEMBL via MoleculeACE)"])
                c.writerow(["Example", f"{kind} (nM)", "n"])
                for i, (_, _, v) in enumerate(picked, 1):
                    code = f"Example {i}" if i % 3 else f"CMP-{i:03d}"            # mixed code styles
                    cell = f"{v:g}".replace(".", ",") if i % 4 == 0 else f"{v:g}"  # decimal comma
                    if i == len(picked):
                        cell = f">{int(v // 10 * 10)}"   # qualifier that is true for the published value
                    if i == 2:
                        cell = "ND"                     # value withheld on purpose
                    c.writerow([code, cell, rnd.choice(["", "2", "3"])])

        (d / "bio_protocols" / "assay_source.txt").write_text(
            PROTOCOL.format(label=label, target=target, kind=kind, source=source), "utf-8")

        with (out / mode / "activity_reference.csv").open("w", newline="") as f:
            c = csv.writer(f)
            c.writerow(["code", "source_row", "ic50_nM", "smiles"])
            for i, (smi, idx, v) in enumerate(picked, 1):
                c.writerow([f"CMP-{i:03d}", idx, f"{v:g}", smi])

    (out / "README.md").write_text(
        f"# {out.name}\n\nReal published data: curated ChEMBL activity for target {target} ({kind}, nM), taken\n"
        f"from the MIT-licensed MoleculeACE benchmark file `{source}` (molML/MoleculeACE).\n"
        f"{len(picked)} compounds of one congeneric series, {picked[0][2]:g}..{picked[-1][2]:g} nM.\n"
        "Built by `tools/build_real_sets.py`; values and structures are copied as published.\n"
        "`clean/` presents them plainly, `messy/` in patent-table style (mixed codes, decimal comma,\n"
        "a qualifier row, an ND row). `activity_reference.csv` is the gold file and is not fed to the tool.\n",
        "utf-8")


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--src", required=True, type=Path, help="folder with MoleculeACE <CHEMBLxxxx>_<type>.csv files")
    ap.add_argument("--out", default=Path("data"), type=Path)
    ap.add_argument("--n", type=int, default=24, help="compounds per set")
    ap.add_argument("--start", type=int, default=3, help="first set number (set03 by default)")
    a = ap.parse_args(argv)

    files = sorted(p for p in a.src.glob("CHEMBL*_*.csv"))
    if not files:
        raise SystemExit(f"no CHEMBL*_*.csv in {a.src}")
    num = a.start
    for p in files:
        m = re.match(r"(CHEMBL\d+)_(\w+)", p.stem)
        if not m:
            continue
        target, kind = m.group(1), m.group(2)
        print(f"{p.name}:")
        rows = read_source(p)
        picked = pick_series(rows, a.n)
        if not picked:
            print(f"  no Markush-covered series of {a.n} compounds, skipped")
            continue
        out = a.out / f"set{num:02d}_{target.lower()}_{kind.lower()}"
        write_set(out, picked, target, kind, p.name)
        print(f"  -> {out} ({len(picked)} compounds, {picked[0][2]:g}..{picked[-1][2]:g} nM)")
        num += 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
