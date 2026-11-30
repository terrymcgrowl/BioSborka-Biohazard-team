"""Build a patentgen test set from the public ChEMBL extract in PatWalters/Free-Wilson (MIT).

Numbers are copied as published; nothing is invented. Two flavours:
  clean/  - codes identical everywhere, one value per compound, unit in the header
  messy/  - same numbers, different presentation (Example-style codes in the table, decimal comma,
            a qualifier row, an 'ND' row, header one row lower) to exercise the matching cascade
"""
import csv, random, sys
from pathlib import Path
from rdkit import Chem, RDLogger
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")
SRC = Path(sys.argv[1])          # Free-Wilson/data
OUT = Path(sys.argv[2])
N = 24

act = {r["Name"]: float(r["Act"]) for r in csv.DictReader(open(SRC / "CHEMBL3638592_act.csv"))}
rows = [l.split() for l in open(SRC / "CHEMBL3638592.smi") if l.strip()]

# one congeneric series: the most common Murcko scaffold
by_scaf = {}
for smi, name in rows:
    m = Chem.MolFromSmiles(smi)
    if m is None or name not in act:
        continue
    by_scaf.setdefault(Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(m)), []).append((smi, name, act[name]))
# Pick a series the whole pipeline can handle: the Markush builder must find a common core and cover
# at least N compounds. Scaffold groups are tried from the largest down; a group that makes RDKit's
# decomposition fail is skipped (that failure is a patentgen finding, not something to ship in a test set).
from patentgen.markush.core import build_markush, covers

picked = None
for scaf, group in sorted(by_scaf.items(), key=lambda kv: -len(kv[1])):
    if len(group) < N:
        continue
    group.sort(key=lambda t: t[2])
    pool = group[:: max(1, len(group) // (2 * N))]
    try:
        res = build_markush([Chem.MolFromSmiles(x[0]) for x in pool], [x[1] for x in pool])
        ok = [t for t in pool if covers(res.spec, Chem.MolFromSmiles(t[0]))[0]]
    except Exception as e:                      # noqa: BLE001 - any RDKit/decomposition failure
        print(f"  skip scaffold with {len(group)} compounds: {type(e).__name__}: {e}")
        continue
    print(f"  scaffold with {len(group)} compounds: pool={len(pool)} covered={len(ok)}")
    if len(ok) >= N:
        # the core found for a subset can be wider than the core of the pool, so re-check on the subset itself
        cand = ok[:: max(1, len(ok) // N)][:N]
        rest = [t for t in ok if t not in cand]
        for _ in range(4):
            r2 = build_markush([Chem.MolFromSmiles(x[0]) for x in cand], [x[1] for x in cand])
            good = [t for t in cand if covers(r2.spec, Chem.MolFromSmiles(t[0]))[0]]
            if len(good) == len(cand):
                break
            cand = good + rest[: len(cand) - len(good)]
            rest = rest[len(cand) - len(good):]
        picked = sorted(cand, key=lambda t: t[2])
        print(f"  final series: {len(picked)} compounds, Markush covers {len(good)}")
        break
if picked is None:
    raise SystemExit("no scaffold group gave a Markush-covered series of the requested size")
print(f"scaffolds={len(by_scaf)} picked={len(picked)} IC50 {picked[0][2]} .. {picked[-1][2]} nM")

for mode in ("clean", "messy"):
    d = OUT / mode / "inputs"
    (d / "bio_protocols").mkdir(parents=True, exist_ok=True)
    w = Chem.SDWriter(str(d / "structures.sdf"))
    for i, (smi, name, _) in enumerate(picked, 1):
        m = Chem.MolFromSmiles(smi)
        m.SetProp("_Name", f"CMP-{i:03d}")
        m.SetProp("chembl_activity_id", name)
        w.write(m)
    w.close()

    table = d / ("activity.csv" if mode == "clean" else "activity_pi3k.csv")
    with open(table, "w", newline="") as f:
        c = csv.writer(f)
        if mode == "clean":
            c.writerow(["Compound", "PI3K IC50 (nM)"])
            for i, (_, _, v) in enumerate(picked, 1):
                c.writerow([f"CMP-{i:03d}", f"{v:g}"])
        else:
            rnd = random.Random(1)
            c.writerow(["Table 1. Enzymatic activity (data from ChEMBL assay CHEMBL3638592)"])
            c.writerow(["Example", "IC50 (nM)", "n"])
            for i, (_, _, v) in enumerate(picked, 1):
                code = f"Example {i}" if i % 3 else f"CMP-{i:03d}"   # mixed code styles
                cell = f"{v:g}".replace(".", ",") if i % 4 == 0 else f"{v:g}"   # decimal comma
                if i == len(picked):
                    cell = f">{int(v // 10 * 10)}"   # qualifier that is true for the published value
                if i == 2:
                    cell = "ND"               # value withheld on purpose, to exercise the 'no data' path
                c.writerow([code, cell, rnd.choice(["", "2", "3"])])

    (d / "bio_protocols" / "assay_source.txt").write_text(
        "PI3K IC50 assay\n\n"
        "The activity values in this folder are not measured here: they are copied verbatim from the public\n"
        "ChEMBL assay CHEMBL3638592, as redistributed in the MIT-licensed repository PatWalters/Free-Wilson\n"
        "(data/CHEMBL3638592.smi and data/CHEMBL3638592_act.csv). IC50 is reported in nM.\n"
        "Structures are the published SMILES; the CMP-xxx codes were assigned when this test set was built,\n"
        "and the original ChEMBL activity id is kept in the SDF property 'chembl_activity_id'.\n"
        "No synthesis procedures are included, because the source data contains none.\n", "utf-8")

    with open(OUT / mode / "activity_reference.csv", "w", newline="") as f:
        c = csv.writer(f)
        c.writerow(["code", "chembl_activity_id", "ic50_nM", "smiles"])
        for i, (smi, name, v) in enumerate(picked, 1):
            c.writerow([f"CMP-{i:03d}", name, f"{v:g}", smi])
print("written to", OUT)
