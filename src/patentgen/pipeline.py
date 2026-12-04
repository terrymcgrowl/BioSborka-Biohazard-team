"""J1: end-to-end run and the ``patentgen`` CLI.

    ingest (A2) -> registry + numbering (A3) -> binning (A4) -> Markush + variants (B1-B2) -> SAR ladder (K4)
    -> sections (B3) -> validate (A5) -> Examiner Objections (K5) -> Scope Engine figures (K1-K3, optional) -> DOCX (B4)

Only glue: every step is a public function from docs/INTERFACES.md. Validators warn, they never stop the run.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import sys
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Sequence

from patentgen.models import ActivityBin, PatentDraft, ValidationIssue


@dataclass
class RunResult:
    draft: PatentDraft
    registry: Any
    variants: Any = None  # markush.variants.VariantSet
    variant: str = "medium"
    outputs: dict[str, Path] = field(default_factory=dict)
    report: dict = field(default_factory=dict)
    unmatched: int = 0

    @property
    def issues(self) -> list[ValidationIssue]:
        return self.draft.issues


def parse_bins(items: Sequence[str]) -> list[ActivityBin]:
    """``'ASSAY=A: <50; B: 50-1000'`` items, or paths to text files with one such item per line."""
    from patentgen.bio.binning import parse_bins_spec

    lines: list[str] = []
    for item in items:
        p = Path(item)
        if "=" not in item and p.is_file():
            lines += [ln for ln in p.read_text("utf-8").splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
        else:
            lines.append(item)
    bins: list[ActivityBin] = []
    for ln in lines:
        assay, sep, spec = ln.partition("=")
        if not sep:
            raise ValueError(f"bins must look like 'ASSAY=A: <50; B: 50-1000', got {ln!r}")
        bins += parse_bins_spec(spec, assay.strip())
    return bins


def run(input_dir: str | Path, out_dir: str | Path, *, bins: Sequence[ActivityBin] = (), markush: str = "medium",
        numbering: str = "source", accept_suggestions: bool = False, llm: Any = None, sar_assay: str | None = None,
        target: str | None = None, disease: str | None = None, polish: bool = False, scope: bool = False,
        docx_name: str = "draft.docx", title: str | None = None, no_markush: bool = False,
        cliffs: bool = True, novelty: bool = True, verbose: bool = False,
        categories_only: Sequence[str] = (),
        log: Callable[[str], None] = print) -> RunResult:
    from patentgen.ingest import ingest_folder
    from patentgen.registry import accept_candidates, assign_numbers, build_from_ingest, render_placeholders

    out = Path(out_dir)
    out.mkdir(parents=True, exist_ok=True)
    report: dict = {"input": str(input_dir), "llm": bool(llm)}
    issues: list[ValidationIssue] = []

    ing = ingest_folder(input_dir, llm=llm)
    report["files"] = ing.files
    # input fingerprints make a run reproducible / comparable (idea from burokratin)
    report["input_sha256"] = {rel: hashlib.sha256((Path(input_dir) / rel).read_bytes()).hexdigest()
                              for rel in sorted(ing.files)}
    issues += ing.issues
    log(f"[ingest] files={len(ing.files)} compounds={len(ing.compounds)} syntheses={len(ing.syntheses)} "
        f"protocols={len(ing.protocols)} results={len(ing.results)}")

    if not verbose:  # ingest re-enables the RDKit log
        from rdkit import RDLogger
        RDLogger.DisableLog("rdApp.*")
    reg = build_from_ingest(ing)
    if accept_suggestions:
        log(f"[registry] accepted suggestions: {accept_candidates(reg)}")
    assign_numbers(reg, numbering)
    syntheses, results = reg.attach(ing.syntheses, ing.results)
    issues += reg.issues
    links = Counter(l.status for l in reg.links)
    report["registry"] = {
        "compounds": [{"id": c.id, "patent_number": c.patent_number, "smiles": c.smiles, "inchikey": c.inchikey,
                       "source_codes": c.source_codes} for c in reg.compounds],
        "code_to_number": reg.code_to_number(), "links": dict(links),
        "review_queue": [{"ref": i.compound_ref, "file": i.file, "reason": i.reason,
                          "candidates": [c.compound_id for c in i.candidates]} for i in reg.review_queue]}
    log(f"[registry] compounds={len(reg.compounds)} links={dict(links)} review_queue={len(reg.review_queue)}")

    def render(text: str) -> str:
        return render_placeholders(text, reg.numbering, code_to_number=reg.code_to_number()).text

    protocols = list(ing.protocols)
    if llm is not None:  # lab notes in another language -> patent English, number-checked (render.translate)
        from patentgen.render.translate import translate_inputs
        syntheses, protocols, tr_issues, tr_stats = translate_inputs(syntheses, protocols, llm)
        issues += tr_issues
        report["translation"] = tr_stats
        log(f"[translate] paragraphs translated={tr_stats['translated']} kept_original={tr_stats['kept']}")

    draft = PatentDraft(title=title or "", compounds=list(reg.compounds), syntheses=list(syntheses),
                        protocols=list(protocols), results=list(results), links=list(reg.links),
                        activity_bins=list(bins))
    res = RunResult(draft=draft, registry=reg, variant=markush, report=report, unmatched=len(reg.review_queue))

    br = None
    if bins:
        from patentgen.bio.binning import bin_results
        br = bin_results(results, bins)
        issues += br.issues
        table = br.table.copy()
        num = {c.id: c.patent_number for c in reg.compounds}
        table.insert(0, ("compound", "patent_number"), [num.get(i) for i in table.index])
        res.outputs["activity"] = out / "activity.csv"
        table.sort_values(("compound", "patent_number")).to_csv(res.outputs["activity"])
        log(f"[bio] binned {br.table.shape[0]} compounds")

    appendices: list[Callable[[Any], None]] = []
    comps = [c for c in reg.compounds if c.smiles]
    vs = None
    try:
        if no_markush:
            raise ValueError("disabled by --no-markush")
        from rdkit import Chem
        from patentgen.markush import core as mk, variants as vr
        if not verbose:  # registry/markush imports switch the RDKit log back on
            from rdkit import RDLogger
            RDLogger.DisableLog("rdApp.*")
        mres = mk.build_markush([Chem.MolFromSmiles(c.smiles) for c in comps], [c.id for c in comps])
        rtable = vr.table_from_decomposition(mres.decomposition)
        vs = vr.build_variants(rtable, use_llm=bool(llm), client=llm)
    except (ValueError, RuntimeError) as e:  # too few molecules / RDKit invariant on odd series
        if not no_markush:
            issues.append(ValidationIssue(severity="error", code="MARKUSH_FAILED", message=str(e)))
        log(f"[markush] skipped: {e}")
    if vs is not None:
        res.variants = vs
        issues += list(mres.issues) + list(vs.issues)
        res.outputs["markush_comparison"] = out / "markush_comparison.csv"
        vs.comparison.to_csv(res.outputs["markush_comparison"])
        spec = vs.specs[markush]
        draft.markush = mk.to_models_spec(spec)
        report["markush"] = {"core_smarts": spec.core_smarts, "glossary": spec.glossary, "summary": vs.summary}
        log(f"[markush] {', '.join(f'{k}={m.n_covered}/{m.n_input}' for k, m in vs.metrics.items())}")

        sar_out = _sar(res, rtable, vs, bins, br, sar_assay, out, log)
        issues += sar_out.issues if sar_out else []

        if llm is not None:  # K6b: verified IUPAC names (OPSIN round trip), skipped without Java
            from patentgen.registry.names import name_compounds
            named, name_issues = name_compounds(list(draft.compounds), llm)
            draft.compounds = named
            issues += name_issues
        from patentgen.render import sections as sec
        activity, act_issues = sec.activity_from_binning(br, results) if br is not None else ({}, [])
        issues += act_issues
        from patentgen.render.docx_export import assay_target
        assays = [sec.AssayInfo(id=a, label=assay_target(a)) for a in dict.fromkeys(b.assay_id for b in bins)]
        ctx = sec.SectionContext(spec=spec, compounds=list(draft.compounds), syntheses=list(syntheses),
                                 protocols=list(protocols), assays=assays, bins=list(bins), activity=activity,
                                 use=sec.UseSpec(target=target, disease=disease),
                                 narrowings=sar_out.ladder.to_narrowings() if sar_out else [])
        bundle = sec.build_sections(ctx, polish=polish and llm is not None, client=llm)
        draft.issues = issues
        sec.store_in_draft(draft, bundle)
        issues = draft.issues
        res.outputs["claims"] = out / "claims.txt"
        res.outputs["claims"].write_text(render(bundle.claims.text) + "\n", "utf-8")
        try:
            from patentgen.render.claims_tree import plot_claims_tree
            res.outputs["claims_tree"] = plot_claims_tree(bundle.claims.claims, out / "claims_tree.png")
        except Exception as e:  # noqa: BLE001 - matplotlib is a dev extra; the figure is a reading aid
            log(f"[claims-tree] skipped: {type(e).__name__}: {e}")
        log(f"[sections] {len(bundle.claims.claims)} claims from the {markush} variant")

        issues += _validate(draft, reg, spec, log)
        found_cliffs = _cliffs(res, rtable, comps, results, bins, sar_assay, out, log) if cliffs else None
        nov_rep = _novelty(res, comps, log) if novelty else None
        appendices.append(_redteam(res, bundle, spec, rtable, sar_out, results, comps, render, out, log,
                                   cliffs=found_cliffs, novelty=nov_rep))
        if scope:
            appendices.append(_scope(res, vs, rtable, comps, br, bins, out, log))
    else:
        issues += _validate(draft, reg, None, log)

    if llm is not None and getattr(llm, "budget_exhausted", False):
        issues.append(ValidationIssue(
            severity="warning", code="LLM_BUDGET_EXHAUSTED",
            message=f"LLM time budget ({llm.budget_s:g} s) ran out after {llm.requests} requests; the remaining "
                    "text blocks and names were processed without the LLM (deterministic path). "
                    "Run again: answers already received are cached, or raise PATENTGEN_LLM_BUDGET_S."))
    draft.issues = issues
    from patentgen.render.docx_export import export_docx
    res.outputs["docx"] = export_docx(draft, reg, out / docx_name, include_review_notes=True, title=title,
                                      appendices=[a for a in appendices if a])
    from patentgen.render.provenance import add_traceability
    add_traceability(res.outputs["docx"], draft, reg)  # K6a
    # clean copy for filing: PCT title page, description, examples, claims, abstract (no review material)
    filing_title = title or (f"Compounds as {target} inhibitors and uses thereof" if target
                             else "Compounds and uses thereof")
    res.outputs["application"] = export_docx(draft, reg, out / "application.docx", filing=True, title=filing_title,
                                            categories_only=categories_only)
    report["issues"] = [i.model_dump() for i in issues]
    if llm is not None and getattr(llm, "usage", None):
        report["llm_usage"] = dict(llm.usage)  # which provider answered how many calls; "cache" = disk hits
    if llm is not None and hasattr(llm, "requests"):
        report["llm_requests"] = llm.requests
        report["llm_seconds"] = round(llm.elapsed(), 1)
        report["llm_budget_exhausted"] = bool(llm.budget_exhausted)
    res.outputs["report"] = out / "report.json"
    res.outputs["report"].write_text(json.dumps(report, ensure_ascii=False, indent=2, default=str), "utf-8")
    log(summary_text(res))
    return res


def _sar(res: RunResult, rtable, vs, bins, br, sar_assay, out: Path, log):
    if br is None:
        return None
    from patentgen.scope import sar
    assays = list(dict.fromkeys(b.assay_id for b in bins))
    assay = sar_assay or assays[0]
    if assay not in assays:
        log(f"[sar] skipped: no bins for assay {assay!r}")
        return None
    s = sar.build_sar(rtable, vs, sar.categories_from_binning(br, assay), sar.category_order(bins, assay),
                      base=res.variant)
    num = {c.id: c.patent_number for c in res.registry.compounds}
    df = s.table.copy()
    df["best_compound"] = [num.get(x, x) for x in df["best_compound"]]
    df["compounds"] = [", ".join(str(num.get(i.strip(), i.strip())) for i in v.split(",") if i.strip())
                       for v in df["compounds"]]
    res.outputs["sar_table"] = out / "sar_table.csv"
    df.to_csv(res.outputs["sar_table"], index=False)
    res.report["sar"] = {
        "assay": assay, "tiers": [{"name": t.name, "species": [num.get(i) for i in t.species],
                                   "restrictions": {k: [c.label for c in v] for k, v in t.restrictions.items()}}
                                  for t in s.ladder.tiers],
        "inactive_in_scope": [f.compound_id for f in s.inactive_in_scope]}
    log(f"[sar] assay={assay} tiers={[t.name for t in s.ladder.tiers]} inactive_in_scope={len(s.inactive_in_scope)}")
    return s


def _cliffs(res: RunResult, rtable, comps, results, bins, sar_assay, out: Path, log):
    """Activity cliffs + Free-Wilson contributions for one assay (scope.cliffs)."""
    from patentgen.scope import cliffs as cl
    assays = [b.assay_id for b in bins] or sorted({r.assay_id for r in results})
    assay = sar_assay or (assays[0] if assays else None)
    if assay is None:
        return []
    values = cl.values_nM(results, assay)
    if len(values) < 3:
        log(f"[cliffs] skipped: {len(values)} numeric values for assay {assay!r}")
        return []
    found = cl.find_cliffs({c.id: c.smiles for c in comps}, values, table=rtable)
    num = {c.id: c.patent_number for c in res.registry.compounds}
    res.report["cliffs"] = {"assay": assay, "n": len(found),
                            "pairs": [{"strong": num.get(c.strong, c.strong), "weak": num.get(c.weak, c.weak),
                                       "similarity": c.similarity, "fold": c.fold,
                                       "changed": sorted(c.changes)} for c in found[:10]]}
    fw = cl.free_wilson(rtable, values) if rtable is not None else None
    if fw is not None:
        res.outputs["free_wilson"] = out / "free_wilson.csv"
        fw.table.to_csv(res.outputs["free_wilson"], index=False)
        res.report["free_wilson"] = {"baseline_pIC50": fw.baseline, "r2": fw.r2, "n_compounds": fw.n_compounds}
    log(f"[cliffs] assay={assay} cliffs={len(found)}" + (f" free_wilson r2={fw.r2}" if fw else ""))
    return found


def _novelty(res: RunResult, comps, log):
    """K9 offline: are the example scaffolds already in SureChEMBL?"""
    from patentgen.novelty import check_novelty
    rep = check_novelty({c.id: c.smiles for c in comps})
    res.report["novelty"] = rep.summary() | ({"reason": rep.reason} if rep.reason else {})
    log(f"[novelty] {rep.status}: " + (rep.reason or
        f"{rep.n_scaffold_known}/{len(rep.hits)} scaffolds already in {rep.database}"))
    return rep


def _validate(draft: PatentDraft, reg, spec, log) -> list[ValidationIssue]:
    try:
        from patentgen.validate import run_all
    except ImportError:  # A5 not merged yet
        log("[validate] skipped: patentgen.validate.run_all is not available yet")
        return [ValidationIssue(severity="info", code="VALIDATOR_MISSING", message="A5 validator not available")]
    found = list(run_all(draft, reg, spec=spec))
    log(f"[validate] issues={dict(Counter(i.severity for i in found))}")
    return found


def _redteam(res: RunResult, bundle, spec, rtable, sar_out, results, comps, render, out: Path, log,
             cliffs=None, novelty=None):
    from patentgen.validate import redteam as rt
    inp = rt.RedTeamInput(
        claims=bundle.claims.claims, spec=spec, table=rtable, selected=spec,
        restrictions=rt.restrictions_from_ladder(sar_out.ladder) if sar_out else {},
        inactive=sar_out.inactive_in_scope if sar_out else None, results=list(results),
        compound_ids=[c.id for c in comps], cliffs=cliffs, novelty=novelty)
    rep = rt.run_redteam(inp)
    res.outputs["examiner_objections"] = out / "examiner_objections.md"
    text = rt.to_markdown(rep, render=render)
    if novelty is not None:
        from patentgen import novelty as nov
        num = {c.id: c.patent_number for c in res.registry.compounds}
        text += "\n" + nov.to_markdown(novelty, numbers=num, order=[c.id for c in comps])
    res.outputs["examiner_objections"].write_text(text, "utf-8")
    rt.write_docx(rep, out / "examiner_objections.docx", render=render)
    res.report["redteam"] = {"counts": rep.counts(), "skipped": rep.skipped}
    log(f"[redteam] findings={rep.counts()}")
    return lambda doc: rt.add_docx_section(doc, rep, render=render)


def _scope(res: RunResult, vs, rtable, comps, br, bins, out: Path, log):
    """K1-K3: Scope Slider, chemical space map, scope-vs-support curve, hold-out check."""
    try:
        from patentgen.scope import holdout, slider
        from patentgen.scope import map as smap
    except ImportError as e:  # matplotlib / scikit-learn live in the dev extra
        log(f"[scope] skipped: {e}")
        return None
    try:
        sl = slider.run_slider(vs, rtable, n=300, seed=0)
        ho = holdout.run_holdout(rtable)
        curve = smap.plot_scope_curve(sl, out / "scope_curve.png")
        cats = smap.categories_from_binning(br, bins)
        space = smap.plot_scope_map([c.smiles for c in comps], sl.metrics[-1].sampled_smiles, cats,
                                    out / "scope_map.png", ids=[c.id for c in comps])
    except Exception as e:  # noqa: BLE001 - the Scope Engine is an add-on; never stop the run
        log(f"[scope] failed: {type(e).__name__}: {e}")
        return None
    sl.table.to_csv(out / "scope_slider.csv")
    if not ho.table.empty:
        ho.table.to_csv(out / "holdout.csv")
        res.outputs["holdout"] = out / "holdout.csv"
    res.outputs.update(scope_curve=curve, scope_map=space, scope_slider=out / "scope_slider.csv")
    res.report["scope"] = {"knee": res_knee(sl), "slider": slider.describe(sl), "holdout": ho.text}
    res.draft.issues = res.draft.issues + list(sl.issues) + list(ho.issues)
    log(f"[scope] steps={len(sl)} knee={res_knee(sl)}; {ho.text[:80]}...")
    return lambda doc: smap.add_docx_figures(doc, space, curve, holdout_text=ho.text,
                                             slider_text=slider.describe(sl))


def res_knee(sl) -> str | None:
    k = sl.knee_step
    return None if k is None else str(k.get("generalized"))


def summary_text(res: RunResult) -> str:
    lines = ["=" * 60, f"Compounds found:       {len(res.draft.compounds)}",
             f"Unmatched records:     {res.unmatched} (review queue)"]
    if res.variants is not None:
        for k, m in res.variants.metrics.items():
            mark = "  <- claim 1" if k == res.variant else ""
            lines.append(f"Coverage {k:<7}        {m.n_covered}/{m.n_input} ({m.coverage:.0%}){mark}")
    sev = Counter(i.severity for i in res.issues)
    lines.append(f"Validator issues:      error={sev['error']} warning={sev['warning']} info={sev['info']}")
    for i in [i for i in res.issues if i.severity == "error"][:5]:
        lines.append(f"  ! {i.code}: {i.message[:90]}")
    for k, p in res.outputs.items():
        lines.append(f"{k:<22} {p}")
    lines.append("=" * 60)
    return "\n".join(lines)


def _client(enabled: bool):
    if not enabled:
        return None
    from patentgen.llm import client_from_env
    return client_from_env(cache_dir=os.environ.get("PATENTGEN_CACHE", ".cache"))


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="patentgen", description="Draft patent application from a folder of inputs")
    sub = ap.add_subparsers(dest="cmd", required=True)
    r = sub.add_parser("run", help="ingest -> registry -> binning -> markush -> sections -> validate -> docx")
    r.add_argument("input_pos", nargs="?", metavar="INPUT", help="input folder (same as --input)")
    r.add_argument("--input", help="folder with SDF, tables, synthesis/, bio_protocols/ ('gold' is skipped)")
    r.add_argument("--out", default="out", help="output folder (default ./out)")
    r.add_argument("--docx", default="draft.docx", help="DOCX file name inside --out")
    r.add_argument("--bins", action="append", default=[], metavar="ASSAY=SPEC|FILE",
                   help="activity bins, e.g. 'usp1_ic50=A: <50; B: 50-1000; C: >=1000', or a file of such lines")
    r.add_argument("--markush", default="medium", choices=["narrow", "medium", "broad"])
    r.add_argument("--numbering", default="source", choices=["source", "synthesis", "series"])
    r.add_argument("--accept-suggestions", action="store_true", help="accept single 'number' suggestions in review")
    r.add_argument("--sar-assay", default=None, help="assay for the SAR ladder (default: first in --bins)")
    r.add_argument("--target", default=None, help="target for method claims, e.g. USP1")
    r.add_argument("--disease", default=None, help="disease for method claims, e.g. cancer")
    r.add_argument("--title", default=None)
    r.add_argument("--llm", action="store_true",
                   help="Claude → ChatGPT → Yandex (or LLM_BASE_URL/LLM_API_KEY/LLM_MODEL)")
    r.add_argument("--polish", action="store_true", help="let the LLM reword connecting paragraphs (needs --llm)")
    r.add_argument("--scope", action="store_true", help="Scope Engine K1-K3: slider, map, hold-out (needs dev extra)")
    r.add_argument("--no-cliffs", action="store_true", help="skip activity cliffs and Free-Wilson")
    r.add_argument("--no-novelty", action="store_true", help="skip the offline novelty radar (SureChEMBL)")
    r.add_argument("--no-markush", action="store_true", help="skip Markush, claims, SAR, red-team and scope")
    r.add_argument("--categories-only", action="append", default=[], metavar="ASSAY",
                   help="assay whose values appear in application.docx as activity categories only (repeatable)")
    r.add_argument("--verbose", action="store_true", help="show RDKit log messages")
    a = ap.parse_args(argv)
    inp = a.input or a.input_pos
    if not inp:
        ap.error("give the input folder: patentgen run --input DIR")
    run(inp, a.out, bins=parse_bins(a.bins), markush=a.markush, numbering=a.numbering,
        accept_suggestions=a.accept_suggestions, llm=_client(a.llm), sar_assay=a.sar_assay, target=a.target,
        disease=a.disease, polish=a.polish, scope=a.scope, docx_name=a.docx, title=a.title,
        no_markush=a.no_markush, cliffs=not a.no_cliffs, novelty=not a.no_novelty, verbose=a.verbose,
        categories_only=a.categories_only)
    return 0


if __name__ == "__main__":
    sys.exit(main())
