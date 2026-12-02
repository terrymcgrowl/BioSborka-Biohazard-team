"""Compare a generated claim set with the claims of the real patent the test set was built from.

    python tools/claims_vs_patent.py --report <out>/report.json --patent-text <patent.txt> [--claims-start-re CLAIMS]

The patent text is not redistributed here: pass a local text extraction of the published application
(e.g. `pdftotext -layout WO2023083285A1.pdf wo.txt`).

Measured, nothing estimated:
  real_claims / gen_claims        number of claims in the published claim set and in the generated one
  real_variables / gen_variables  substituent variables defined in claim 1 of each
  term_overlap                    share of the substituent-class terms of the generated claim 1 glossary that
                                  also occur in the real claim 1 (a generated term that the real patent does
                                  not use is reported, so the number can be checked by eye)
  real_examples_covered           share of the patent's own example compounds that the generated claim 1 covers,
                                  taken from the benchmark field coverage_<variant> when a --coverage is given

The point of the comparison is scope language, not identity: two drafters never write the same claim set.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

#: substituent-class words worth comparing; a generated glossary entry is reduced to these
TERMS = ("hydrogen", "halo", "halogen", "cyano", "nitro", "oxo", "amino", "alkyl", "alkenyl", "alkynyl",
         "heteroalkyl", "haloalkyl", "hydroxyalkyl", "aminoalkyl", "alkoxy", "cycloalkyl", "heterocycloalkyl",
         "heteroaryl", "phenyl", "naphthyl", "carbamoyl", "sulfonyl", "sulfinyl", "carboxy", "acyl", "ester",
         "amide", "urea", "carbocycle", "heterocycle")


def claim_blocks(text: str, start_re: str = r"WHAT IS CLAIMED IS|^\s*CLAIMS\s*$") -> list[str]:
    """Split the claims part of a patent text into numbered claims."""
    m = re.search(start_re, text, re.M)
    body = text[m.end():] if m else text
    body = re.sub(r"\n\s*(WO|US|EP)\s?\d[\d /]*\s+\S+\s*\n", "\n", body)   # running headers
    body = re.sub(r"\n\s*\d{1,4}\s*\n", "\n", body)                        # page numbers
    parts = re.split(r"\n\s*(\d{1,3})\.\s", "\n" + body)
    out, i = [], 1
    while i + 1 < len(parts) + 1 and i + 1 <= len(parts) - 1:
        out.append(parts[i + 1])
        i += 2
    return out


def variables(claim1: str) -> list[str]:
    """Variables a claim defines: 'X1 is ...', 'each of R1, R3 ... is ...', 'ring A is ...', 'm is 1, 2'."""
    found: list[str] = []
    for line in claim1.splitlines():
        m = re.match(r"\s*(?:each of\s+)?((?:ring\s+[A-Z]|[A-Za-z]{1,2}\d{0,2})"
                     r"(?:\s*(?:,|,?\s*and)\s*(?:ring\s+[A-Z]|[A-Za-z]{1,2}\d{0,2}))*)\s+(?:is|are)\b", line)
        if not m:
            continue
        for v in re.split(r"\s*,\s*|\s+and\s+", m.group(1)):
            v = re.sub(r"^(?:and|or)\s+", "", v.strip())
            if v and v.lower() not in ("the", "and", "or", "wherein", "two", "one") and v not in found:
                found.append(v)
    return found


def terms_of(text: str) -> set[str]:
    low = text.lower()
    return {t for t in TERMS if re.search(rf"\b{t}\b", low)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--report", required=True, type=Path, help="report.json of a patentgen run")
    ap.add_argument("--patent-text", required=True, type=Path, help="text extraction of the published patent")
    ap.add_argument("--claims-start-re", default=r"WHAT IS CLAIMED IS|^\s*CLAIMS\s*$")
    ap.add_argument("--coverage", default=None, help="measured share of the patent examples covered (from the benchmark)")
    ap.add_argument("--out", default=None, type=Path, help="write the result as JSON here as well")
    a = ap.parse_args(argv)

    rep = json.loads(a.report.read_text())
    gen_glossary: dict[str, str] = (rep.get("markush") or {}).get("glossary") or {}
    gen_claims = rep.get("claims") or (rep.get("redteam") or {}).get("claims")
    if not isinstance(gen_claims, int):   # count them in the claims.txt written next to the report
        ct = a.report.with_name("claims.txt")
        gen_claims = len(re.findall(r"^\s*\d{1,3}\.\s", ct.read_text("utf-8"), re.M)) if ct.exists() else None
    claims = claim_blocks(a.patent_text.read_text("utf-8", errors="replace"), a.claims_start_re)
    real1 = claims[0] if claims else ""

    gen_terms = terms_of(" ; ".join(gen_glossary.values()))
    real_terms = terms_of(real1)
    shared = sorted(gen_terms & real_terms)
    only_gen = sorted(gen_terms - real_terms)
    res = {
        "real_claims": len(claims),
        "gen_claims": gen_claims if isinstance(gen_claims, int) else (len(gen_claims or []) or "n/a"),
        "real_variables": variables(real1),
        "gen_variables": sorted(gen_glossary),
        "term_overlap": round(len(shared) / len(gen_terms), 2) if gen_terms else "n/a",
        "terms_shared": shared,
        "terms_only_generated": only_gen,
        "real_examples_covered": a.coverage or "n/a (pass --coverage from the benchmark)",
    }
    print(json.dumps(res, indent=2, ensure_ascii=False))
    if a.out:
        a.out.write_text(json.dumps(res, indent=2, ensure_ascii=False), "utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
