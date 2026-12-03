"""K7: benchmark of the patentgen pipeline on the prepared patent packages vs a naive one-prompt LLM baseline.

    python tools/benchmark.py [--llm] [--llm-pipeline] [--full] [--out benchmark]   # <out>/results.md, .json, .png

Datasets: every package data/set<NN>_*/{clean,messy} is picked up automatically. Gold is either a hand-checked
gold/ folder (set01, from the patent text) or activity_reference.csv (the real published structures and values,
sets 02+). Only measured numbers are written; a metric that cannot be measured is reported as n/a with the
reason. The baseline needs an LLM (Claude→ChatGPT→Yandex keys, or LLM_BASE_URL/LLM_API_KEY/LLM_MODEL).

With --full, each package is additionally put through one real `patentgen run --scope`, which adds the metrics
a user sees: wall-clock seconds, number of claims, K5 examiner objections by severity, K4 SAR tiers, the K1
scope-slider knee and the size of the generated DOCX.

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
#: every package under data/ named set<NN>_<slug>, keyed by its set number ('set01', 'set02', ...)
DIRS = {d.name.split("_")[0]: d for d in sorted((ROOT / "data").glob("set[0-9][0-9]_*")) if d.is_dir()}
DATASETS = [(s, m) for s in sorted(DIRS) for m in ("clean", "messy") if (DIRS[s] / m).is_dir()]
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
    if (d / "gold").is_dir():       # set01: patent text split into inputs + a hand-checked gold folder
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
def run_pipeline(setname: str, mode: str, accept: bool = False, llm=None) -> dict:
    from rdkit import Chem, RDLogger
    from patentgen import validate
    from patentgen.bio.binning import bin_results, parse_bins_spec
    from patentgen.ingest import ingest_folder
    from patentgen.markush import core as mk, variants as vr
    from patentgen.registry import accept_candidates, assign_numbers, build_from_ingest
    from patentgen.render import sections as sec

    gold = load_gold(setname, mode)
    res = ingest_folder(DIRS[setname] / mode / "inputs", llm=llm)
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


# ------------------------------------------------------------------------------------------- full run
def run_full(setname: str, mode: str, out_root: Path, llm=None) -> dict:
    """One full `patentgen run --scope` on the package: what the user actually gets, and how long it takes.

    Reported: wall-clock seconds, claim count, K5 examiner objections by severity, K4 SAR tiers,
    the scope slider knee (K1) and the size of the generated DOCX."""
    import time

    from patentgen import pipeline
    from patentgen.bio.binning import parse_bins_spec

    gold = load_gold(setname, mode)
    bins = []
    if gold["bins"]:            # set01: the activity classes the patent itself uses
        bins = [b for aid, spec in gold["bins"].items() for b in parse_bins_spec(spec, aid)]
    else:                       # value sets: tertiles of the published values of this very set
        from patentgen.ingest import ingest_folder
        vals = sorted(float(v) for *_, v in gold["facts"])
        lo, hi = vals[len(vals) // 3], vals[2 * len(vals) // 3]
        spec = f"A: <{lo:g}; B: {lo:g}-{hi:g}; C: >={hi:g}"
        for aid in sorted({r.assay_id for r in ingest_folder(DIRS[setname] / mode / "inputs").results}):
            bins += parse_bins_spec(spec, aid)
    out = out_root / f"{setname}_{mode}"
    t0 = time.monotonic()
    try:
        res = pipeline.run(DIRS[setname] / mode / "inputs", out, bins=bins, scope=True, llm=llm, log=lambda *_: None)
    except Exception as e:  # noqa: BLE001 - a failed run is a result too
        return {"full_error": f"{type(e).__name__}: {e}", "seconds": round(time.monotonic() - t0, 1)}
    rep = res.report
    counts = (rep.get("redteam") or {}).get("counts") or {}
    docx = out / "draft.docx"
    m = {"seconds": round(time.monotonic() - t0, 1),
         "n_claims": len(res.draft.claims),
         "objections_high": counts.get("high", 0),
         "objections_medium": counts.get("medium", 0),
         "objections_low": counts.get("low", 0),
         "sar_tiers": len((rep.get("sar") or {}).get("tiers") or []),
         "docx_kb": round(docx.stat().st_size / 1024) if docx.exists() else "n/a"}
    if llm is not None:  # what the LLM added: verified IUPAC names (K6b), its calls and time, budget hit
        comps = [c for c in res.draft.compounds if c.smiles]
        m["names_verified"] = sum(bool(c.names) for c in comps) / len(comps) if comps else "n/a"
        m["llm_requests"] = rep.get("llm_requests", "n/a")
        m["llm_seconds"] = rep.get("llm_seconds", "n/a")
        m["llm_budget_hit"] = rep.get("llm_budget_exhausted", "n/a")
    knee = (rep.get("scope") or {}).get("knee")
    if knee:
        m["scope_knee"] = knee
    return m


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
SHOWN = ["structures_found", "link_accuracy", "activity_accuracy", "coverage_narrow", "coverage_medium",
         "coverage_broad", "holdout_narrow", "holdout_medium", "holdout_broad"]


def _fmt(v) -> str:
    return f"{v:.2f}" if isinstance(v, float) else str(v)


def _mode_of(name: str) -> str:
    return name.split("/", 1)[1]


def _summary(rows: dict, keys: list[str]) -> list[str]:
    """Median / min / max of every numeric metric, grouped by presentation mode (clean, messy, ...)."""
    modes = list(dict.fromkeys(_mode_of(n) for n in rows))
    lines = ["| metric | " + " | ".join(f"{m} (median, min-max)" for m in modes) + " |",
             "|---" * (len(modes) + 1) + "|"]
    for k in keys:
        cells = []
        for m in modes:
            bools = [v for n, r in rows.items() if _mode_of(n) == m
                     for v in [r.get(k)] if isinstance(v, bool)]
            if bools:
                cells.append(f"{sum(bools)}/{len(bools)} true")
                continue
            vals = sorted(v for n, r in rows.items() if _mode_of(n) == m
                          for v in [r.get(k)] if isinstance(v, (int, float)) and not isinstance(v, bool))
            cells.append("n/a" if not vals else
                         f"{vals[len(vals) // 2]:.2f} ({vals[0]:.2f}-{vals[-1]:.2f})" if isinstance(vals[0], float)
                         else f"{vals[len(vals) // 2]:g} ({vals[0]:g}-{vals[-1]:g})")
        lines.append(f"| {k} | " + " | ".join(cells) + " |")
    return lines


def write_report(rows: dict, base: dict, out: Path) -> None:
    keys = list(dict.fromkeys(k for r in rows.values() for k in r))
    lines = ["# K7 benchmark", "",
             f"Measured on the {len(DIRS)} packages in `data/` ({len(rows)} runs); generated by `tools/benchmark.py`. "
             "Shares are 0..1. n/a = not measured (reason given). Every number comes from published data: no "
             "metric is estimated and no activity value is invented.", "",
             "## Summary over all datasets", ""]
    lines += _summary(rows, keys)
    lines += ["", "## Per dataset", "", "| dataset | " + " | ".join(keys) + " |", "|---" * (len(keys) + 1) + "|"]
    lines += [f"| {n} | " + " | ".join(_fmt(r.get(k, "n/a")) for k in keys) + " |" for n, r in rows.items()]
    lines += ["", "## Naive baseline (one LLM prompt, no registry, no validation)", ""]
    if not base:
        lines.append("Not run: no LLM configured (`--llm` with Claude/OpenAI/Yandex keys or LLM_*).")
    else:
        bkeys = list(dict.fromkeys(k for r in base.values() for k in r))
        lines += ["| metric | " + " | ".join(base) + " |", "|---" * (len(base) + 1) + "|"]
        lines += [f"| {k} | " + " | ".join(_fmt(r.get(k, "n/a")) for r in base.values()) + " |" for k in bkeys]
    (out / "results.md").write_text("\n".join(lines) + "\n", "utf-8")
    (out / "results.json").write_text(json.dumps({"pipeline": rows, "baseline": base}, indent=2, ensure_ascii=False))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    shown = [k for k in SHOWN if any(isinstance(r.get(k), float) for r in rows.values())]
    modes = list(dict.fromkeys(_mode_of(n) for n in rows))

    # results.png: median per metric and presentation mode, with the min-max range of the datasets
    fig, ax = plt.subplots(figsize=(10, 4.5))
    w = 0.8 / max(len(modes), 1)
    for i, m in enumerate(modes):
        med, lo, hi = [], [], []
        for k in shown:
            vals = sorted(v for n, r in rows.items() if _mode_of(n) == m
                          for v in [r.get(k)] if isinstance(v, float))
            med.append(vals[len(vals) // 2] if vals else 0.0)
            lo.append(med[-1] - (vals[0] if vals else 0.0))
            hi.append((vals[-1] if vals else 0.0) - med[-1])
        xs = [x + i * w for x in range(len(shown))]
        ax.bar(xs, med, w, label=f"{m} (n={sum(_mode_of(n) == m for n in rows)})")
        ax.errorbar(xs, med, yerr=[lo, hi], fmt="none", ecolor="black", elinewidth=0.8, capsize=2)
    ax.set_xticks([x + 0.4 - w / 2 for x in range(len(shown))], shown, rotation=20, ha="right")
    ax.set_ylim(0, 1.05)
    ax.set_ylabel("share (median, bars = min..max over datasets)")
    ax.set_title(f"patentgen on real published data: {len(DIRS)} datasets, measured")
    ax.legend(fontsize=8, loc="upper left", bbox_to_anchor=(1.01, 1))
    fig.tight_layout()
    fig.savefig(out / "results.png", dpi=150)
    plt.close(fig)

    # results_heatmap.png: every dataset separately, so a weak set is visible instead of averaged away
    names = list(rows)
    data = [[rows[n].get(k) if isinstance(rows[n].get(k), float) else float("nan") for k in shown] for n in names]
    fig, ax = plt.subplots(figsize=(1.1 * len(shown) + 3, 0.32 * len(names) + 2))
    im = ax.imshow(data, vmin=0, vmax=1, cmap="RdYlGn", aspect="auto")
    ax.set_xticks(range(len(shown)), shown, rotation=30, ha="right")
    ax.set_yticks(range(len(names)), names, fontsize=7)
    for i in range(len(names)):
        for j in range(len(shown)):
            v = data[i][j]
            ax.text(j, i, "n/a" if v != v else f"{v:.2f}", ha="center", va="center", fontsize=6)
    fig.colorbar(im, ax=ax, shrink=0.6, label="share")
    ax.set_title("per dataset, measured")
    fig.tight_layout()
    fig.savefig(out / "results_heatmap.png", dpi=150)
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--out", default="benchmark")
    ap.add_argument("--llm", action="store_true", help="also run the naive baseline with the configured LLM")
    ap.add_argument("--full", action="store_true",
                    help="also run one full 'patentgen run --scope' per package (timing, claims, objections, DOCX)")
    ap.add_argument("--llm-pipeline", action="store_true",
                    help="run patentgen itself with the configured LLM (text parsing, names) instead of deterministic")
    ap.add_argument("--providers", default="",
                    help="LLM providers to use, in order, e.g. 'yandex' (= env PATENTGEN_LLM_PROVIDERS)")
    ap.add_argument("--sets", default="", help="comma-separated set numbers to limit the run, e.g. set01,set03")
    a = ap.parse_args(argv)
    if a.providers:
        os.environ["PATENTGEN_LLM_PROVIDERS"] = a.providers
    warnings.filterwarnings("ignore")
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    datasets = DATASETS
    if a.sets:
        want = {s.strip() for s in a.sets.split(",") if s.strip()}
        datasets = [(s, m) for s, m in DATASETS if s in want]
    pipe_llm = None
    if a.llm_pipeline:
        from patentgen.llm import client_from_env
        cache = os.environ.get("PATENTGEN_CACHE", ".cache")
    rows = {}
    for s, m in datasets:
        print(f"[{s}/{m}]", flush=True)
        if a.llm_pipeline:  # a fresh client per package: its own time budget and request count
            pipe_llm = client_from_env(cache_dir=cache, budget_s=None)
        rows[f"{s}/{m}"] = run_pipeline(s, m, llm=pipe_llm)
        if a.full:
            rows[f"{s}/{m}"].update(run_full(s, m, out / "runs", llm=pipe_llm))
    for s, m in datasets:
        if m == "messy":
            print(f"[{s}/{m}+accept]", flush=True)
            rows[f"{s}/{m}+accept"] = run_pipeline(s, m, accept=True, llm=pipe_llm)
    base = {}
    if a.llm:
        from patentgen.llm import client_from_env
        client = client_from_env(cache_dir=os.environ.get("PATENTGEN_CACHE", ".cache"))
        base = {f"{s}/{m}": run_baseline(s, m, client) for s, m in datasets}
    write_report(rows, base, out)
    print((out / "results.md").read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
