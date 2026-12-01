"""K7: benchmark of the patentgen pipeline on the prepared patent packages vs a naive one-prompt LLM baseline.

    python tools/benchmark.py [--llm] [--out benchmark]          # writes <out>/results.md, results.json, results.png

Datasets: data/set01_wo2023083285/{clean,messy} (gold/mapping.json, gold/activity_classes.json) and
data/set02_chembl3638592/{clean,messy} (activity_reference.csv). Only measured numbers are written; a metric that
cannot be measured is reported as n/a with the reason. The baseline needs an LLM (LLM_BASE_URL/LLM_API_KEY/LLM_MODEL).

Metrics (pipeline):
  structures_found  share of gold structures present in the registry (InChIKey connectivity layer)
  link_accuracy     share of gold (file, code) references / assay rows linked to the right structure
  numbering_gapless registry numbers are exactly 1..N
  activity_accuracy share of gold activity facts reproduced (set01: category with the gold bins; set02: IC50 within 1 %)
  coverage_<v>      share of compounds covered by the Markush variant v (narrow/medium/broad)
  holdout_<v>       K3 hold-out coverage if scope.holdout exists, else n/a
  val_errors / val_warnings   A5 validator issue counts on the generated draft
Baseline: one prompt with all input text, no registry or validation; scored on activity_accuracy by compound code.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import re
import sys
import warnings
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATASETS = [("set01", "clean"), ("set01", "messy"), ("set02", "clean"), ("set02", "messy")]
DIRS = {"set01": ROOT / "data" / "set01_wo2023083285", "set02": ROOT / "data" / "set02_chembl3638592"}
SET02_BINS = "A: <50; B: 50-200; C: >=200"


def _ik(smiles: str | None) -> str | None:
    from rdkit import Chem
    from rdkit.Chem.inchi import MolToInchiKey
    m = Chem.MolFromSmiles(smiles) if smiles else None
    return MolToInchiKey(m)[:14] if m is not None else None


def _slug(s: str) -> str:
    return re.sub(r"[^a-z0-9]+", "_", s.lower()).strip("_")


def _digits(code: str) -> int | None:
    d = re.findall(r"\d+", code or "")
    return int(d[-1]) if d else None


# ------------------------------------------------------------------------------------------- gold
def load_gold(setname: str, mode: str) -> dict:
    """Uniform gold: {'by_number': {n: inchikey14}, 'codes': [(file, code, n)], 'facts': [(n, assay, expected)],
    'kind': 'category'|'value', 'bins': {assay_id: spec}}."""
    d = DIRS[setname] / mode
    if setname == "set01":
        m = json.loads((d / "gold" / "mapping.json").read_text())
        a = json.loads((d / "gold" / "activity_classes.json").read_text())
        by_n = {c["patent_number"]: _ik(c["smiles"]) for c in m["compounds"]}
        codes = [(f, code, c["patent_number"]) for c in m["compounds"] for f, code in c["codes"].items()
                 if not f.endswith(".sdf")]
        spec = "; ".join(f"{k}: " + (f"<{hi:g}" if not lo else f">={lo:g}" if hi is None else f"{lo:g}-{hi:g}")
                         for k, (lo, hi) in a["bins"].items())
        assays = {name: f"{_slug(name)}_ic50" for name in a["assays"]}
        facts = [(int(n), assays[name], cat) for n, row in a["classes"].items() for name, cat in row.items() if cat]
        return {"by_number": by_n, "codes": codes, "facts": facts, "kind": "category",
                "bins": {aid: spec for aid in assays.values()}, "code_to_number": m["code_to_patent_number"]}
    rows = list(csv.DictReader((d / "activity_reference.csv").open()))
    by_n = {_digits(r["code"]): _ik(r["smiles"]) for r in rows}
    return {"by_number": by_n, "codes": [], "facts": [(_digits(r["code"]), None, float(r["ic50_nM"])) for r in rows],
            "kind": "value", "bins": {}, "code_to_number": {}}


# ------------------------------------------------------------------------------------------- pipeline
def run_pipeline(setname: str, mode: str, accept: bool = False) -> dict:
    from rdkit import Chem, RDLogger
    from patentgen import validate
    from patentgen.bio.binning import bin_results, parse_bins_spec
    from patentgen.ingest import ingest_folder
    from patentgen.markush import core as mk, variants as vr
    from patentgen.registry import accept_candidates, assign_numbers, build_from_ingest
    from patentgen.render import sections as sec

    gold = load_gold(setname, mode)
    res = ingest_folder(DIRS[setname] / mode / "inputs")
    reg = build_from_ingest(res)
    if accept:  # same as --accept-suggestions: one click accepting every unique 'number' suggestion
        accept_candidates(reg)
    numbering = assign_numbers(reg, "source")
    syn, results = reg.attach(res.syntheses, res.results)
    RDLogger.DisableLog("rdApp.*")
    ik_of = {c.id: _ik(c.smiles) for c in reg.compounds}
    gold_iks = set(gold["by_number"].values())
    out: dict = {"n_gold": len(gold_iks), "n_registry": len(reg.compounds), "review_queue": len(reg.review_queue)}
    out["structures_found"] = len(gold_iks & set(ik_of.values())) / len(gold_iks)

    # links
    if gold["codes"]:
        ok = sum(ik_of.get(reg.compound_for(f, code)) == gold["by_number"][n] for f, code, n in gold["codes"])
        out["link_accuracy"] = ok / len(gold["codes"])
    else:  # set02: every assay row linked to the structure of the same row number
        ok = sum(ik_of.get(r.compound_id) == gold["by_number"].get(_digits(r.compound_ref)) for r in results)
        out["link_accuracy"] = ok / max(len(results), 1)
    nums = sorted(numbering.values())
    out["numbering_gapless"] = nums == list(range(1, len(nums) + 1))

    # activity
    bins = []
    assay_ids = sorted({r.assay_id for r in results})
    for aid in assay_ids:
        bins += parse_bins_spec(gold["bins"].get(aid, SET02_BINS), aid)
    br = bin_results(results, bins)
    cid_of_ik = {ik: cid for cid, ik in ik_of.items()}
    hit = 0
    for n, aid, exp in gold["facts"]:
        cid = cid_of_ik.get(gold["by_number"].get(n))
        for a in ([aid] if aid else assay_ids):
            cell = br.cells.get((cid, a)) if cid else None
            if cell is None:
                continue
            if gold["kind"] == "category" and cell.category == exp:
                hit += 1
            elif gold["kind"] == "value" and cell.value_nM is not None and abs(cell.value_nM - exp) <= 0.01 * exp:
                hit += 1
    out["activity_accuracy"] = hit / len(gold["facts"])

    # Markush coverage, hold-out, validator
    comps = [c for c in reg.compounds if c.smiles]
    try:
        mres = mk.build_markush([Chem.MolFromSmiles(c.smiles) for c in comps], [c.id for c in comps])
        table = vr.table_from_decomposition(mres.decomposition)
        vs = vr.build_variants(table)
        for v, spec in vs.specs.items():
            out[f"coverage_{v}"] = sum(mk.covers(spec, Chem.MolFromSmiles(c.smiles))[0] for c in comps) / len(comps)
        out.update(_holdout(comps))
        cells, _ = sec.activity_from_binning(br, results)
        ctx = sec.SectionContext(spec=vs.specs["medium"], compounds=comps, syntheses=syn, protocols=res.protocols,
                                 assays=[sec.AssayInfo(a, a) for a in assay_ids], bins=bins, activity=cells)
        draft = res.to_draft().model_copy(update={"compounds": reg.compounds, "syntheses": syn, "results": results,
                                                  "activity_bins": bins})
        sec.store_in_draft(draft, sec.build_sections(ctx))
        issues = validate.run_all(draft, reg, spec=vs.specs["medium"])
        out["val_errors"] = sum(i.severity == "error" for i in issues)
        out["val_warnings"] = sum(i.severity == "warning" for i in issues)
    except Exception as e:  # report, never hide: the metric becomes n/a
        out["markush_error"] = f"{type(e).__name__}: {e}"
    return out


def _holdout(comps) -> dict:
    try:
        from patentgen.scope import holdout  # K3 (role B)
    except ImportError:
        return {"holdout": "n/a (scope/holdout.py, K3, not in main yet)"}
    try:
        from rdkit import Chem
        df = holdout.holdout_coverage([Chem.MolFromSmiles(c.smiles) for c in comps], [c.id for c in comps])
        return {f"holdout_{v}": float(df.loc[v, "mean_coverage" if "mean_coverage" in df.columns else "mean"]) for v in df.index}
    except Exception as e:
        return {"holdout": f"n/a ({type(e).__name__}: {e})"}


# ------------------------------------------------------------------------------------------- baseline
BASELINE_SYSTEM = "You extract data from patent input files. Reply with JSON only."
BASELINE_PROMPT = ("Below are all input files of a patent application (structures, activity tables, synthesis notes). "
                   "List every exemplified compound with its activity values as written. Reply as JSON: "
                   '{"compounds": [{"code": "...", "smiles": "...", "activities": {"<assay name>": "<value as written>"}}]}'
                   "\n\nFILES:\n")


def _inputs_text(folder: Path) -> str:
    from patentgen.ingest.sdf import read_sdf
    parts = []
    for p in sorted(folder.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix == ".sdf":
            recs, _ = read_sdf(p)
            body = "\n".join(f"{(r.compound.source_codes or ['?'])[0]}\t{r.compound.smiles}" for r in recs)
        elif p.suffix in (".txt", ".csv"):
            body = p.read_text("utf-8", errors="replace")
        elif p.suffix == ".docx":
            from docx import Document
            body = "\n".join(x.text for x in Document(str(p)).paragraphs)
        elif p.suffix == ".xlsx":
            import openpyxl
            wb = openpyxl.load_workbook(p, data_only=True)
            body = "\n".join("\t".join("" if v is None else str(v) for v in row) for ws in wb for row in ws.iter_rows(values_only=True))
        else:
            continue
        parts.append(f"=== {p.relative_to(folder)}\n{body}")
    return "\n\n".join(parts)


def run_baseline(setname: str, mode: str, client) -> dict:
    from patentgen.bio.binning import bin_results, parse_bins_spec
    from patentgen.ingest.values import parse_value
    from patentgen.models import AssayResult, Source

    gold = load_gold(setname, mode)
    text = _inputs_text(DIRS[setname] / mode / "inputs")
    try:
        ans = client.complete_json(BASELINE_PROMPT + text, {"type": "object"}, system=BASELINE_SYSTEM)
    except Exception as e:
        return {"error": f"{type(e).__name__}: {e}"}
    norm = {re.sub(r"\s+", "", k).lower(): v for k, v in gold["code_to_number"].items()}
    results, gold_iks, found = [], set(gold["by_number"].values()), set()
    for c in ans.get("compounds", []):
        code = str(c.get("code", ""))
        n = norm.get(re.sub(r"\s+", "", code).lower()) if norm else _digits(code)
        found.add(_ik(c.get("smiles")))
        for assay, raw in (c.get("activities") or {}).items():
            pv = parse_value(str(raw), default_unit="nM")
            aid = f"{_slug(assay.split('(')[0]).removesuffix('_ic50')}_ic50" if gold["kind"] == "category" else "x"
            if n is None or pv.value is None:
                continue
            results.append(AssayResult(compound_ref=str(n), assay_id=aid, value=pv.value, unit=pv.unit or "nM",
                                       relation=pv.relation, value_max=pv.value_max, source=Source(file="llm")))
    bins = []
    for aid in {r.assay_id for r in results}:
        bins += parse_bins_spec(gold["bins"].get(aid, SET02_BINS), aid)
    br = bin_results(results, bins, key="compound_ref")
    hit = 0
    for n, aid, exp in gold["facts"]:
        cell = br.cells.get((str(n), aid or "x"))
        if cell is None:
            continue
        hit += (cell.category == exp) if gold["kind"] == "category" else (
            cell.value_nM is not None and abs(cell.value_nM - exp) <= 0.01 * exp)
    return {"n_compounds": len(ans.get("compounds", [])), "structures_found": len(gold_iks & found) / len(gold_iks),
            "activity_accuracy": hit / len(gold["facts"])}


# ------------------------------------------------------------------------------------------- report
SHOWN = ["structures_found", "link_accuracy", "activity_accuracy", "coverage_narrow", "coverage_medium", "coverage_broad"]


def _fmt(v) -> str:
    return f"{v:.2f}" if isinstance(v, float) else str(v)


def write_report(rows: dict, base: dict, out: Path) -> None:
    keys = list(dict.fromkeys(k for r in rows.values() for k in r))
    lines = ["# K7 benchmark", "", "Measured on the packages in `data/`; generated by `tools/benchmark.py`. "
             "Shares are 0..1. n/a = not measured (reason given).", "", "## Pipeline", "",
             "| metric | " + " | ".join(rows) + " |", "|---" * (len(rows) + 1) + "|"]
    lines += [f"| {k} | " + " | ".join(_fmt(r.get(k, "n/a")) for r in rows.values()) + " |" for k in keys]
    lines += ["", "## Naive baseline (one LLM prompt, no registry, no validation)", ""]
    if not base:
        lines.append("Not run: no LLM configured (`--llm` with LLM_BASE_URL/LLM_API_KEY/LLM_MODEL).")
    else:
        bkeys = list(dict.fromkeys(k for r in base.values() for k in r))
        lines += ["| metric | " + " | ".join(base) + " |", "|---" * (len(base) + 1) + "|"]
        lines += [f"| {k} | " + " | ".join(_fmt(r.get(k, "n/a")) for r in base.values()) + " |" for k in bkeys]
    (out / "results.md").write_text("\n".join(lines) + "\n", "utf-8")
    (out / "results.json").write_text(json.dumps({"pipeline": rows, "baseline": base}, indent=2, ensure_ascii=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(10, 4))
    w = 0.8 / len(rows)
    for i, (name, r) in enumerate(rows.items()):
        ax.bar([x + i * w for x in range(len(SHOWN))], [r.get(k) if isinstance(r.get(k), float) else 0 for k in SHOWN],
               w, label=name)
    ax.set_xticks([x + 0.4 - w / 2 for x in range(len(SHOWN))], SHOWN, rotation=20, ha="right")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("share")
    ax.set_title("patentgen pipeline, measured")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.tight_layout()
    fig.savefig(out / "results.png", dpi=150)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default="benchmark")
    ap.add_argument("--llm", action="store_true", help="also run the naive baseline with the configured LLM")
    a = ap.parse_args(argv)
    warnings.filterwarnings("ignore")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    rows = {f"{s}/{m}": run_pipeline(s, m) for s, m in DATASETS}
    rows.update({f"{s}/{m}+accept": run_pipeline(s, m, accept=True) for s, m in DATASETS if m == "messy"})
    base = {}
    if a.llm:
        from patentgen.llm import client_from_env
        client = client_from_env(cache_dir=os.environ.get("PATENTGEN_CACHE", ".cache"))
        base = {f"{s}/{m}": run_baseline(s, m, client) for s, m in DATASETS}
    write_report(rows, base, out)
    print((out / "results.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
