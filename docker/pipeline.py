"""Run the finished stages of patentgen on one input folder and write a report.

    ingest (A2) -> registry + numbering (A3) -> activity binning (A4, optional) -> Markush + variants (B1-B3)

This is a thin wrapper around the public API in docs/INTERFACES.md for use inside the Docker image;
it does not add any logic of its own. Output: <out>/report.json, <out>/activity.csv (if --bins),
<out>/markush_comparison.csv, and a short summary on stdout.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
from collections import Counter
from pathlib import Path


def _llm(enabled: bool):
    if not enabled:
        return None
    from patentgen.llm import client_from_env
    return client_from_env(cache_dir=os.environ.get("PATENTGEN_CACHE", ".cache"))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("input", help="folder with inputs (SDF, tables, synthesis/, bio_protocols/); 'gold' is skipped")
    ap.add_argument("--out", default="/work/out", help="output folder (default /work/out)")
    ap.add_argument("--numbering", default="source", choices=["source", "synthesis", "series"])
    ap.add_argument("--bins", action="append", default=[], metavar="ASSAY=SPEC",
                    help="activity bins, e.g. 'usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >10000' (repeatable)")
    ap.add_argument("--accept-suggestions", action="store_true",
                    help="accept every review item that has exactly one 'number' suggestion")
    ap.add_argument("--llm", action="store_true", help="use the LLM from LLM_BASE_URL/LLM_API_KEY/LLM_MODEL")
    ap.add_argument("--no-markush", action="store_true", help="skip Markush / variants")
    ap.add_argument("--verbose", action="store_true", help="show RDKit log messages")
    a = ap.parse_args(argv)

    from patentgen.ingest import ingest_folder
    from patentgen.registry import accept_candidates, assign_numbers, build_from_ingest, opsin_available

    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    llm = _llm(a.llm)
    report: dict = {"input": str(a.input), "opsin": opsin_available(), "llm": bool(llm)}

    res = ingest_folder(a.input, llm=llm)
    report["files"] = res.files
    print(f"[ingest] files={len(res.files)} compounds={len(res.compounds)} syntheses={len(res.syntheses)} "
          f"protocols={len(res.protocols)} results={len(res.results)}")

    reg = build_from_ingest(res)
    if a.accept_suggestions:
        print(f"[registry] accepted suggestions: {accept_candidates(reg)}")
    numbering = assign_numbers(reg, a.numbering)
    syntheses, results = reg.attach(res.syntheses, res.results)
    report["registry"] = {
        "compounds": [{"id": c.id, "patent_number": c.patent_number, "smiles": c.smiles, "inchikey": c.inchikey,
                       "source_codes": c.source_codes} for c in reg.compounds],
        "code_to_number": reg.code_to_number(),
        "links": Counter(l.status for l in reg.links),
        "review_queue": [{"ref": i.compound_ref, "file": i.file, "reason": i.reason,
                          "candidates": [c.compound_id for c in i.candidates]} for i in reg.review_queue],
    }
    print(f"[registry] compounds={len(reg.compounds)} numbered={len(numbering)} "
          f"links={dict(report['registry']['links'])} review_queue={len(reg.review_queue)}")

    issues = list(res.issues) + list(reg.issues)

    if a.bins:
        from patentgen.bio.binning import bin_results, legend_text, parse_bins_spec
        bins = []
        for item in a.bins:
            assay, _, spec = item.partition("=")
            bins += parse_bins_spec(spec, assay.strip())
        br = bin_results(results, bins)
        issues += br.issues
        table = br.table.copy()
        num = {c.id: c.patent_number for c in reg.compounds}
        table.insert(0, ("compound", "patent_number"), [num.get(i) for i in table.index])
        table.sort_values(("compound", "patent_number")).to_csv(out / "activity.csv")
        assays = sorted({b.assay_id for b in bins})
        report["activity_legend"] = {s: legend_text([b for b in bins if b.assay_id == s]) for s in assays}
        print(f"[bio] binned table: {br.table.shape[0]} compounds -> {out / 'activity.csv'}")

    if not a.no_markush:
        from rdkit import Chem
        from patentgen.markush import core as mk, variants as vr
        if not a.verbose:  # patentgen re-enables the RDKit log after ingest, so silence it here
            from rdkit import RDLogger
            RDLogger.DisableLog("rdApp.*")
        comps = [c for c in reg.compounds if c.smiles]
        try:
            mres = mk.build_markush([Chem.MolFromSmiles(c.smiles) for c in comps], [c.id for c in comps])
            vs = vr.build_variants(vr.table_from_decomposition(mres.decomposition), use_llm=bool(llm), client=llm)
            vs.comparison.to_csv(out / "markush_comparison.csv")
            issues += list(mres.issues) + list(vs.issues)
            report["markush"] = {"core_smarts": mres.spec.core_smarts, "glossary": mres.spec.glossary,
                                 "summary": vs.summary, "nesting_ok": vs.nesting.ok}
            print(f"[markush] core={mres.spec.core_smarts}")
            print(vs.summary)
        except ValueError as e:
            report["markush"] = {"error": str(e)}
            print(f"[markush] skipped: {e}")

    report["issues"] = [i.model_dump() if hasattr(i, "model_dump") else str(i) for i in issues]
    sev = Counter(i["severity"] if isinstance(i, dict) else "?" for i in report["issues"])
    (out / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), "utf-8")
    print(f"[done] issues={dict(sev)} -> {out / 'report.json'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
