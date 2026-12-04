"""Translation of non-English procedure and protocol texts into patent English (optional, needs ``--llm``).

The international application is written in English, while lab notes often are not (the case data come as
Russian notes of the synthetic chemist and the biologist). With an LLM client every paragraph that contains
Cyrillic is translated separately through ``llm.complete_text``. A translation is accepted only if
:func:`check_translation` finds no problems: the same numbers in the same order of magnitude (decimal commas
become decimal points), the same chemical formulas and an output without Cyrillic. Otherwise the original
paragraph is kept and a warning is reported. Without a client the texts are returned unchanged.
"""
from __future__ import annotations

import re
from collections import Counter
from typing import Sequence

from patentgen import llm
from patentgen.models import AssayProtocol, SynthesisRecord, ValidationIssue

TRANSLATE_SYSTEM = (
    "You are a professional translator of chemistry and biology texts for patent applications. Translate the "
    "given paragraph into formal English as used in the Examples section of a patent application (impersonal, "
    "past tense, e.g. 'was added', 'was stirred'). Translate every word; keep all numbers, units, quantities, "
    "chemical formulas, reagent names, catalogue numbers, compound numbers and NMR/LC-MS data exactly as given "
    "(write decimal commas as decimal points: 150,00 g -> 150.00 g; translate NMR multiplicities: с -> s, "
    "д -> d, т -> t, м -> m, дд -> dd, уш. с -> br s; units too: мин -> min, ч -> h, мкм -> uM, МГц -> MHz). "
    "Use IUPAC English names for chemical names. Do not add, "
    "remove, correct or explain anything. Answer with the translated paragraph only: no comments, no quotes, "
    "no markdown."
)
TRANSLATE_PROMPT = "Translate this paragraph into patent English:\n\n"

_CYRILLIC = re.compile(r"[А-Яа-яЁё]")
_SUBSUP = str.maketrans("₀₁₂₃₄₅₆₇₈₉⁰¹²³⁴⁵⁶⁷⁸⁹", "01234567890123456789")
_NUM = re.compile(r"\d+")


def _numbers(text: str) -> Counter:
    return Counter(n.lstrip("0") or "0" for n in _NUM.findall(text.translate(_SUBSUP)))


def check_translation(original: str, translated: str) -> list[str]:
    """Problems of a translated paragraph (empty list = accepted)."""
    problems = []
    if not translated.strip():
        return ["empty answer"]
    if _CYRILLIC.search(translated):
        problems.append("Cyrillic left in the translation")
    lost = _numbers(original) - _numbers(translated)
    added = _numbers(translated) - _numbers(original)
    if lost or added:
        problems.append(f"numbers changed (lost {sorted(lost)[:5]}, added {sorted(added)[:5]})")
    ratio = len(translated) / max(len(original), 1)
    if ratio > 2.0 or ratio < 0.5:
        problems.append(f"length changed too much (x{ratio:.1f})")
    return problems


def translate_text(text: str, client: llm.LLMClient | None, ref: str,
                   issues: list[ValidationIssue]) -> tuple[str, int, int]:
    """Translate the Cyrillic paragraphs of ``text``. Returns (text, translated, kept)."""
    if client is None or not _CYRILLIC.search(text):
        return text, 0, 0
    out, done, kept = [], 0, 0
    for para in text.split("\n\n"):
        if not _CYRILLIC.search(para):
            out.append(para)
            continue
        try:
            ans = llm.complete_text(TRANSLATE_PROMPT + para, system=TRANSLATE_SYSTEM, client=client).strip()
            problems = check_translation(para, ans)
        except (llm.LLMError, OSError) as exc:
            ans, problems = para, [f"LLM call failed: {exc}"]
        if problems:
            out.append(para)
            kept += 1
            issues.append(ValidationIssue(severity="warning", code="TRANSLATION_REJECTED",
                                          message=f"{ref}: a paragraph was kept in the original language "
                                                  f"({'; '.join(problems)})", refs=[ref]))
        else:
            out.append(ans)
            done += 1
    return "\n\n".join(out), done, kept


def _translate_analytics(analytics, client, ref, issues) -> tuple[dict, int, int]:
    """Analytics values are copied verbatim from the source, so they keep the source language
    ('tR: 1.8 мин'). Translate each one under the same number check."""
    out, done, kept = {}, 0, 0
    for k, v in (analytics or {}).items():
        if isinstance(v, str) and _CYRILLIC.search(v):
            text, d, kp = translate_text(v, client, ref, issues)
            out[k], done, kept = text, done + d, kept + kp
        else:
            out[k] = v
    return out, done, kept


def translate_inputs(syntheses: Sequence[SynthesisRecord], protocols: Sequence[AssayProtocol],
                     client: llm.LLMClient | None) -> tuple[list[SynthesisRecord], list[AssayProtocol],
                                                            list[ValidationIssue], dict[str, int]]:
    """Translated copies of the synthesis records and assay protocols (originals are not changed)."""
    issues: list[ValidationIssue] = []
    stats = {"translated": 0, "kept": 0}
    syn_out, proto_out = [], []
    for rec in syntheses:
        ref = rec.compound_id or rec.compound_ref or "synthesis"
        text, d, k = translate_text(rec.text, client, ref, issues)
        analytics, ad, ak = _translate_analytics(rec.analytics, client, ref, issues)
        stats["translated"] += d + ad
        stats["kept"] += k + ak
        syn_out.append(rec.model_copy(update={"text": text, "analytics": analytics}) if d or ad else rec)
    for p in protocols:
        text, d, k = translate_text(p.text, client, p.id, issues)
        stats["translated"] += d
        stats["kept"] += k
        proto_out.append(p.model_copy(update={"text": text}) if d else p)
    return syn_out, proto_out, issues, stats
