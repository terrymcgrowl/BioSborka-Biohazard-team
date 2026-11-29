"""Compound registry: link compound references from tables/texts to compounds, flag duplicates/salts/stereoisomers.

Cascade (each link stores its method and confidence; nothing ambiguous is linked silently):
  1. code      exact / normalised code (case, spaces, 'Example'/'Cmpd' prefixes, leading zeros) or exact name
  2. structure name -> structure (offline OPSIN) -> InChIKey; for a synthesis block the product name found in its text
  3. alias     codes learned from structure links (an anonymous SDF record gets the codes used in other files)
  4. fuzzy     rapidfuzz on names, only if the match is unique, high and has identical digits
  5. review    everything else goes to the review queue with ranked candidates
"""
from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Optional

from rapidfuzz import fuzz

from patentgen.models import AssayResult, Compound, CompoundLink, Source, SynthesisRecord, ValidationIssue
from patentgen.registry.codes import is_code_like, norm_code
from patentgen.registry.names import (Converter, NoConverter, OpsinConverter, inchikey, mh_of, mol_from_smiles,
                                      opsin_available, parent_key, product_name_from_text)


@dataclass(frozen=True)
class RefOcc:
    file: str
    ref: str
    location: str
    kind: str  # 'synthesis' | 'result'
    product_name: Optional[str] = None
    mh: Optional[float] = None
    intermediate: bool = False


@dataclass
class Candidate:
    compound_id: str
    score: float
    why: str  # code | fuzzy | mass | form


@dataclass
class ReviewItem:
    compound_ref: str
    file: str
    location: str
    reason: str  # ambiguous_code | form_mismatch | structure_not_in_sdf | ambiguous_fuzzy | no_match
    candidates: list[Candidate] = field(default_factory=list)


@dataclass
class RegistryConfig:
    fuzzy_threshold: float = 92.0
    fuzzy_gap: float = 5.0
    fuzzy_floor: float = 70.0
    mass_tol: float = 0.35


@dataclass
class Registry:
    compounds: list[Compound]
    links: list[CompoundLink] = field(default_factory=list)
    review_queue: list[ReviewItem] = field(default_factory=list)
    issues: list[ValidationIssue] = field(default_factory=list)
    merged: dict[str, str] = field(default_factory=dict)  # merged compound id -> kept id
    aliases: dict[str, str] = field(default_factory=dict)  # normalised code -> compound id (learned)
    first_synthesis: dict[str, int] = field(default_factory=dict)
    numbering: dict[str, int] = field(default_factory=dict)

    def by_id(self, cid: str) -> Compound:
        for c in self.compounds:
            if c.id == cid:
                return c
        raise KeyError(cid)

    def _replace(self, cid: str, **upd: Any) -> None:
        self.compounds = [c.model_copy(update=upd) if c.id == cid else c for c in self.compounds]

    def compound_for(self, file: str, ref: str) -> Optional[str]:
        for l in self.links:
            if l.status == "linked" and l.compound_ref == ref and l.source.file == file:
                return l.compound_id
        return None

    def attach(self, syntheses: list[SynthesisRecord], results: list[AssayResult],
               ) -> tuple[list[SynthesisRecord], list[AssayResult]]:
        """Copies of the records with compound_id set where a link exists (compound_ref is kept)."""
        idx = {(l.source.file, l.compound_ref): l.compound_id for l in self.links if l.status == "linked"}

        def fix(r):
            cid = idx.get((r.source.file, r.compound_ref))
            return r.model_copy(update={"compound_id": cid}) if cid else r

        return [fix(s) for s in syntheses], [fix(r) for r in results]

    def code_to_number(self) -> dict[str, int]:
        return {code: c.patent_number for c in self.compounds if c.patent_number for code in c.source_codes}


# ------------------------------------------------------------------ helpers
def _norm_text(s: str) -> str:
    return re.sub(r"[^0-9a-zа-я]+", "", s.lower())


def _digits(s: str) -> str:
    return "".join(ch for ch in s if ch.isdigit())


def _merge_duplicates(compounds: list[Compound], issues: list[ValidationIssue]) -> tuple[list[Compound], dict[str, str]]:
    kept: list[Compound] = []
    by_key: dict[str, int] = {}
    merged: dict[str, str] = {}
    groups: dict[str, list[str]] = {}
    for c in compounds:
        if c.inchikey and c.inchikey in by_key:
            k = kept[by_key[c.inchikey]]
            codes = k.source_codes + [x for x in c.source_codes if x not in k.source_codes]
            names = k.names + [x for x in c.names if x not in k.names]
            kept[by_key[c.inchikey]] = k.model_copy(update={"source_codes": codes, "names": names})
            merged[c.id] = k.id
            groups.setdefault(k.id, [k.id]).append(c.id)
        else:
            if c.inchikey:
                by_key[c.inchikey] = len(kept)
            kept.append(c)
    for kid, ids in groups.items():
        codes = sorted({x for i in ids for c in compounds if c.id == i for x in c.source_codes})
        issues.append(ValidationIssue(severity="warning", code="duplicate_structure", refs=ids,
                                      message=f"identical structures merged into {kid}: {', '.join(ids)} "
                                              f"(codes: {', '.join(codes) or 'none'})"))
    return kept, merged


def _flag_forms(compounds: list[Compound], issues: list[ValidationIssue]) -> None:
    groups: dict[str, list[Compound]] = {}
    for c in compounds:
        m = mol_from_smiles(c.smiles)
        if m is not None:
            groups.setdefault(parent_key(m)[:14], []).append(c)
    for members in groups.values():
        if len(members) < 2:
            continue
        ids = [c.id for c in members]
        salt = any("." in (c.smiles or "") for c in members)
        issues.append(ValidationIssue(
            severity="warning", code="salt_form" if salt else "stereo_variants", refs=ids,
            message=(f"{', '.join(ids)} share the same parent structure ("
                     f"{'salt/solvate forms' if salt else 'stereoisomers/tautomers'}); not merged - decide manually")))


# ------------------------------------------------------------------ build
def build_registry(compounds: list[Compound], refs: list[RefOcc], *, converter: Optional[Converter] = None,
                   config: Optional[RegistryConfig] = None) -> Registry:
    cfg = config or RegistryConfig()
    conv = converter or NoConverter()
    reg = Registry(compounds=[])
    reg.compounds, reg.merged = _merge_duplicates(list(compounds), reg.issues)
    _flag_forms(reg.compounds, reg.issues)

    mols = {c.id: mol_from_smiles(c.smiles) for c in reg.compounds}
    mh = {cid: mh_of(m) for cid, m in mols.items() if m is not None}
    key_idx: dict[str, list[str]] = {}
    conn_idx: dict[str, list[str]] = {}
    code_idx: dict[str, set[str]] = {}
    name_idx: dict[str, set[str]] = {}
    for c in reg.compounds:
        if c.inchikey:
            key_idx.setdefault(c.inchikey, []).append(c.id)
        if mols[c.id] is not None:
            conn_idx.setdefault(parent_key(mols[c.id])[:14], []).append(c.id)
        for code in c.source_codes:
            code_idx.setdefault(norm_code(code), set()).add(c.id)
        for n in c.names:
            name_idx.setdefault(_norm_text(n), set()).add(c.id)

    # unique (file, ref) occurrences in order of appearance; intermediates are not compounds
    uniq: dict[tuple[str, str], RefOcc] = {}
    for r in refs:
        if r.intermediate:
            continue
        k = (r.file, r.ref)
        old = uniq.get(k)
        if old is None:
            uniq[k] = r
        else:
            uniq[k] = RefOcc(old.file, old.ref, old.location, "synthesis" if "synthesis" in (old.kind, r.kind) else old.kind,
                             old.product_name or r.product_name, old.mh if old.mh is not None else r.mh)

    linked: dict[tuple[str, str], tuple[str, str, float]] = {}
    review: dict[tuple[str, str], ReviewItem] = {}
    tentative: dict[tuple[str, str], ReviewItem] = {}

    def cands(ids, why, score=1.0):
        return [Candidate(i, score, why) for i in sorted(ids)]

    # --- 1. codes / exact names
    for k, r in uniq.items():
        hits = code_idx.get(norm_code(r.ref), set())
        nhits = name_idx.get(_norm_text(r.ref), set())
        if len(hits) == 1:
            cid = next(iter(hits))
            exact = r.ref.strip().lower() in {x.strip().lower() for x in reg.by_id(cid).source_codes}
            linked[k] = (cid, "code", 1.0 if exact else 0.95)
        elif len(hits) > 1:
            review[k] = ReviewItem(r.ref, r.file, r.location, "ambiguous_code", cands(hits, "code"))
        elif len(nhits) == 1:
            linked[k] = (next(iter(nhits)), "code", 1.0)

    # --- 2. structures from names (own name, or the product name of a synthesis block)
    for k, r in uniq.items():
        if k in linked or k in review:
            continue
        name = r.ref if not is_code_like(r.ref) else r.product_name
        smi = conv.to_smiles(name) if name else None
        m = mol_from_smiles(smi)
        if m is None:
            continue
        ik = inchikey(m)
        if len(key_idx.get(ik, [])) == 1:
            linked[k] = (key_idx[ik][0], "structure", 1.0)
        elif len(key_idx.get(ik, [])) > 1:
            review[k] = ReviewItem(r.ref, r.file, r.location, "ambiguous_code", cands(key_idx[ik], "form"))
        else:
            forms = conn_idx.get(parent_key(m)[:14], [])
            tentative[k] = (ReviewItem(r.ref, r.file, r.location, "form_mismatch", cands(forms, "form")) if forms else
                            ReviewItem(r.ref, r.file, r.location, "structure_not_in_sdf", []))

    # --- 3. aliases learned from structure links
    learned: dict[str, str] = {}
    conflicted: set[str] = set()
    for (f, ref), (cid, method, _) in list(linked.items()):
        if method != "structure" or not is_code_like(ref):
            continue
        n = norm_code(ref)
        other = learned.get(n) or (next(iter(code_idx[n])) if len(code_idx.get(n, ())) == 1 else None)
        if other and other != cid and n not in conflicted:
            conflicted.add(n)
            reg.issues.append(ValidationIssue(
                severity="error", code="code_conflict", refs=[other, cid],
                message=f"code {ref!r} (normalised {n!r}) points to {other} in one place and to {cid} in another"))
        learned.setdefault(n, cid)
    reg.aliases = {n: c for n, c in learned.items() if n not in conflicted}
    for k, r in uniq.items():
        if k in linked or k in review:
            continue
        n = norm_code(r.ref)
        if is_code_like(r.ref) and n in reg.aliases:
            linked[k] = (reg.aliases[n], "code", 0.9)
            tentative.pop(k, None)

    # --- 4. fuzzy (names only; identical digits required; unique and clearly best)
    for k, r in uniq.items():
        if k in linked or k in review:
            continue
        item = tentative.pop(k, None)
        found: list[Candidate] = []
        if not is_code_like(r.ref):
            q = _norm_text(r.ref)
            for c in reg.compounds:
                best, pool = 0.0, [_norm_text(n) for n in c.names]
                for t in pool:
                    best = max(best, fuzz.ratio(q, t))
                if best >= cfg.fuzzy_floor:
                    found.append(Candidate(c.id, best, "fuzzy"))
            found.sort(key=lambda x: (-x.score, x.compound_id))
            if found:
                top = found[0]
                tdig = [_digits(_norm_text(n)) for n in reg.by_id(top.compound_id).names]
                unique_best = len(found) == 1 or top.score - found[1].score >= cfg.fuzzy_gap
                if top.score >= cfg.fuzzy_threshold and unique_best and _digits(q) in tdig:
                    linked[k] = (top.compound_id, "fuzzy", round(top.score / 100, 4))
                    continue
        if item is None:
            item = ReviewItem(r.ref, r.file, r.location, "ambiguous_fuzzy" if found else "no_match", [])
        if found and not item.candidates:
            item.candidates = found
        if r.mh is not None:
            have = {c.compound_id for c in item.candidates}
            for cid, v in sorted(mh.items()):
                if abs(v - r.mh) <= cfg.mass_tol and cid not in have:
                    item.candidates.append(Candidate(cid, round(1 - abs(v - r.mh) / cfg.mass_tol, 3), "mass"))
        review[k] = item

    # --- links, aggregated codes/names, order of first synthesis
    for k, r in uniq.items():
        src = Source(file=r.file, location=r.location)
        if k in linked:
            cid, method, conf = linked[k]
            reg.links.append(CompoundLink(compound_ref=r.ref, compound_id=cid, method=method, confidence=conf,
                                          status="linked", source=src))
            c = reg.by_id(cid)
            if is_code_like(r.ref):
                if r.ref not in c.source_codes:
                    reg._replace(cid, source_codes=c.source_codes + [r.ref])
            elif r.ref not in c.names:
                reg._replace(cid, names=c.names + [r.ref])
            if r.kind == "synthesis":
                reg.first_synthesis.setdefault(cid, len(reg.first_synthesis))
        else:
            item = review[k]
            top = max((c.score for c in item.candidates if c.why == "fuzzy"), default=0.0)
            reg.links.append(CompoundLink(compound_ref=r.ref, compound_id=None,
                                          method="fuzzy" if top else "none", confidence=round(top / 100, 4),
                                          status="review", source=src))
            reg.review_queue.append(item)
    _suggest_by_number(reg)
    return reg


def _core(code: str) -> Optional[str]:
    """Numeric core of a code regardless of any alphabetic prefix: 'ISM-037' -> '37'."""
    n = re.sub(r"^[a-zа-я]+", "", norm_code(code))
    return n if n.isdigit() else None


def _suggest_by_number(reg: Registry) -> None:
    """Add a 'number' candidate to review items whose numeric core equals a code of exactly the same compound.
    Never links by itself: 'ISM-37' and 'Example 37' may be different series. Confirm with accept_candidates()."""
    idx: dict[str, set[str]] = {}
    for c in reg.compounds:
        for code in c.source_codes:
            core = _core(code)
            if core:
                idx.setdefault(core, set()).add(c.id)
    for item in reg.review_queue:
        core = _core(item.compound_ref) if is_code_like(item.compound_ref) else None
        have = {c.compound_id for c in item.candidates}
        for cid in sorted(idx.get(core, ())) if core else []:
            if cid not in have:
                item.candidates.append(Candidate(cid, 0.7, "number"))


def accept_candidates(reg: Registry, why: str = "number", *, file: Optional[str] = None) -> int:
    """Confirm, in one step, every review item that has exactly one candidate and it comes from `why`
    (human decision -> method 'manual'). Returns the number of references linked."""
    n = 0
    for item in list(reg.review_queue):
        if file is not None and item.file != file:
            continue
        if len(item.candidates) == 1 and item.candidates[0].why == why:
            n += resolve_manually(reg, item.compound_ref, item.candidates[0].compound_id, file=item.file)
    return n


def resolve_manually(reg: Registry, ref: str, compound_id: str, *, file: Optional[str] = None) -> int:
    """Turn review items for `ref` (optionally only in `file`) into manual links. Returns how many were resolved."""
    reg.by_id(compound_id)  # KeyError if unknown
    n = 0
    for i, l in enumerate(reg.links):
        if l.status == "review" and l.compound_ref == ref and (file is None or l.source.file == file):
            reg.links[i] = l.model_copy(update={"compound_id": compound_id, "method": "manual", "confidence": 1.0,
                                                "status": "linked"})
            c = reg.by_id(compound_id)
            if is_code_like(ref):
                if ref not in c.source_codes:
                    reg._replace(compound_id, source_codes=c.source_codes + [ref])
            elif ref not in c.names:
                reg._replace(compound_id, names=c.names + [ref])
            n += 1
    reg.review_queue = [it for it in reg.review_queue
                        if not (it.compound_ref == ref and (file is None or it.file == file))]
    return n


# ------------------------------------------------------------------ ingest glue
def collect_refs(res: Any) -> list[RefOcc]:
    """RefOcc list from an ingest.IngestResult (synthesis records first, then assay results)."""
    out = [RefOcc(file=s.source.file, ref=s.compound_ref, location=s.source.location or "", kind="synthesis",
                  product_name=product_name_from_text(s.text),
                  mh=(s.analytics.get("mh") or [None])[-1] if isinstance(s.analytics.get("mh"), list) else None,
                  intermediate=s.analytics.get("block_kind") == "intermediate") for s in res.syntheses]
    out += [RefOcc(file=r.source.file, ref=r.compound_ref, location=r.source.location or "", kind="result")
            for r in res.results]
    return out


def build_from_ingest(res: Any, *, converter: Optional[Converter] = None,
                      config: Optional[RegistryConfig] = None) -> Registry:
    conv = converter or (OpsinConverter() if opsin_available() else NoConverter())
    return build_registry(res.compounds, collect_refs(res), converter=conv, config=config)
