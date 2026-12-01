"""Run the finished stages of patentgen on one input folder and write a report.

    ingest (A2) -> registry + numbering (A3) -> activity binning (A4, optional) -> Markush + variants (B1-B2)
    -> claims (B3) -> SAR ladder (K4, needs --bins) -> Examiner Objections (K5)

This is a thin wrapper around the public API in docs/INTERFACES.md for use inside the Docker image;
it does not add any logic of its own. Output: <out>/report.json, <out>/activity.csv (if --bins),
<out>/markush_comparison.csv, <out>/claims.txt, <out>/sar_table.csv (if --bins),
<out>/examiner_objections.md and .docx, and a short summary on stdout.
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
    ap.add_argument("--no-markush", action="store_true", help="skip Markush / variants / claims / SAR / red-team")
    ap.add_argument("--markush", default="medium", choices=["narrow", "medium", "broad"],
                    help="Markush variant written in claim 1 (default medium)")
    ap.add_argument("--sar-assay", default=None, metavar="ASSAY",
                    help="assay for the SAR ladder (K4); default: the first assay given in --bins")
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
            rtable = vr.table_from_decomposition(mres.decomposition)
            vs = vr.build_variants(rtable, use_llm=bool(llm), client=llm)
            vs.comparison.to_csv(out / "markush_comparison.csv")
            issues += list(mres.issues) + list(vs.issues)
            report["markush"] = {"core_smarts": mres.spec.core_smarts, "glossary": mres.spec.glossary,
                                 "summary": vs.summary, "nesting_ok": vs.nesting.ok}
            print(f"[markush] core={mres.spec.core_smarts}")
            print(vs.summary)
            issues += _claims_sar_redteam(a, out, report, reg, comps, results, rtable, vs,
                                          bins if a.bins else [], br if a.bins else None)
        except ValueError as e:
            report["markush"] = {"error": str(e)}
            print(f"[markush] skipped: {e}")

    report["issues"] = [i.model_dump() if hasattr(i, "model_dump") else str(i) for i in issues]
    sev = Counter(i["severity"] if isinstance(i, dict) else "?" for i in report["issues"])
    (out / "report.json").write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), "utf-8")
    print(f"[done] issues={dict(sev)} -> {out / 'report.json'}")
    return 0


def _claims_sar_redteam(a, out: Path, report: dict, reg, comps, results, vs_table, vs, bins, br) -> list:
    """B3 claims from the chosen variant, K4 SAR ladder (if bins), K5 Examiner Objections."""
    from patentgen.registry import render_placeholders
    from patentgen.render import sections as sec
    from patentgen.scope import sar
    from patentgen.validate import redteam as rt

    def render(text: str) -> str:
        return render_placeholders(text, reg.numbering, code_to_number=reg.code_to_number()).text

    issues: list = []
    sar_out = None
    if bins and br is not None:
        assays = list(dict.fromkeys(b.assay_id for b in bins))
        assay = a.sar_assay or assays[0]
        if assay not in assays:
            print(f"[sar] skipped: no bins for assay {assay!r}")
        else:
            act = sar.categories_from_binning(br, assay)
            order = sar.category_order(bins, assay)
            sar_out = sar.build_sar(vs_table, vs, act, order, base=a.markush)
            num = {c.id: c.patent_number for c in reg.compounds}
            df = sar_out.table.copy()
            df["best_compound"] = [num.get(x, x) for x in df["best_compound"]]
            df["compounds"] = [", ".join(str(num.get(i.strip(), i.strip())) for i in v.split(",") if i.strip())
                               for v in df["compounds"]]
            df.to_csv(out / "sar_table.csv", index=False)
            issues += sar_out.issues
            report["sar"] = {
                "assay": assay, "order": order,
                "tiers": [{"name": t.name, "restrictions": {k: [c.label for c in v] for k, v in t.restrictions.items()},
                           "species": [num.get(i) for i in t.species]} for t in sar_out.ladder.tiers],
                "inactive_in_scope": [render(f.sentence()) for f in sar_out.inactive_in_scope],
            }
            print(f"[sar] assay={assay} tiers={[t.name for t in sar_out.ladder.tiers]} "
                  f"inactive_in_scope={len(sar_out.inactive_in_scope)} -> {out / 'sar_table.csv'}")
    narrowings = sar_out.ladder.to_narrowings() if sar_out else []
    ctx = sec.SectionContext(spec=vs.specs[a.markush], compounds=list(comps), narrowings=narrowings)
    cres = sec.claims(ctx)
    issues += cres.issues
    (out / "claims.txt").write_text(render(cres.text) + "\n", "utf-8")
    print(f"[claims] {len(cres.claims)} claims from the {a.markush} variant -> {out / 'claims.txt'}")
    inp = rt.RedTeamInput(
        claims=cres.claims, spec=vs.specs[a.markush], table=vs_table, selected=vs.specs[a.markush],
        restrictions=rt.restrictions_from_ladder(sar_out.ladder) if sar_out else {},
        inactive=sar_out.inactive_in_scope if sar_out else None, results=list(results),
        compound_ids=[c.id for c in comps])
    rep = rt.run_redteam(inp)
    issues += rep.issues
    (out / "examiner_objections.md").write_text(rt.to_markdown(rep, render=render), "utf-8")
    rt.write_docx(rep, out / "examiner_objections.docx", render=render)
    report["redteam"] = {"counts": rep.counts(), "skipped": rep.skipped}
    print(f"[redteam] findings={rep.counts()} -> {out / 'examiner_objections.md'}")
    return issues


if __name__ == "__main__":
    sys.exit(main())
