"""Editable DOCX export for :class:`PatentDraft`.

Placeholder substitution is intentionally performed here, at the final rendering step.
"""
from __future__ import annotations

import re
from collections import defaultdict
from pathlib import Path
from typing import Any, Callable, Sequence

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.shared import Inches, Pt
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from patentgen.models import PatentDraft
from patentgen.registry.numbering import render_placeholders


def export_docx(
    draft: PatentDraft,
    registry: Any,
    output_path: str | Path,
    *,
    include_review_notes: bool = False,
    title: str | None = None,
    appendices: Sequence[Callable[[Any], None]] = (),
    filing: bool = False,
    categories_only: Sequence[str] = (),
) -> Path:
    """Build and save an editable patent draft DOCX.

    ``registry`` is the compound Registry used by the pipeline. It must expose
    ``numbering`` and ``code_to_number()``; placeholders are rendered only here.
    ``appendices``: callables ``f(doc)`` that append their own section at the end (e.g.
    ``lambda d: redteam.add_docx_section(d, report)``), called in order after Review notes.
    ``categories_only``: assay ids whose measured values are replaced by their activity category in the table
    (the applicant may want the ranges in the application and the numbers only in the internal copy).
    ``filing=True`` writes the clean application text (the copy that goes to the patent office): PCT title
    page, the sections, claims and abstract only; no Review notes and no appendices.

    Placeholders of :mod:`patentgen.render.sections` are drawn here: ``{{formula:I}}`` -> Markush core picture,
    ``{{structure:ID}}`` -> compound picture, ``{{group:SMILES}}`` -> the group SMILES; ``## Heading`` lines
    become Word headings and ``| a | b |`` blocks become Word tables.
    """
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc = Document()
    _configure(doc)
    patent_title = title or draft.title or "Patent application draft"

    # Title page
    if filing:
        p = doc.add_paragraph("INTERNATIONAL PATENT APPLICATION")
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.paragraph_format.space_before = Pt(110)
        p.runs[0].font.size = Pt(14)
        p.runs[0].bold = True
        p = doc.add_paragraph("filed under the Patent Cooperation Treaty (PCT)")
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.runs[0].font.size = Pt(12)
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(40 if filing else 130)
    run = p.add_run(patent_title.upper() if filing else patent_title)
    run.bold = True
    run.font.size = Pt(20 if filing else 24)
    if not filing:
        p = doc.add_paragraph("Editable patent application draft")
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.runs[0].font.size = Pt(14)
    n_ex = sum(1 for c in draft.compounds if any(s.compound_id == c.id for s in draft.syntheses)) or len(draft.compounds)
    p = doc.add_paragraph(f"Description · Examples ({n_ex}) · Claims ({len(draft.claims)}) · Abstract" if filing
                          else f"Compounds: {len(draft.compounds)}")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    doc.add_page_break()

    if not filing:  # a filed application has no table of contents
        doc.add_heading("Table of Contents", level=1)
        _insert_toc(doc.add_paragraph())
        doc.add_page_break()

    # Patent sections in stable order
    section_order = [("TECHNICAL FIELD", "Technical Field"), ("SUMMARY", "Summary"),
                     ("DETAILED DESCRIPTION", "Detailed Description"),
                     ("EXAMPLES", "Examples"), ("CLAIMS", "Claims")]
    examples_text = draft.sections.get("EXAMPLES", "")
    for key, heading in section_order:
        content = draft.sections.get(key, "")
        if key == "TECHNICAL FIELD" and not content.strip():
            continue
        if key == "CLAIMS" and filing:
            doc.add_page_break()
        doc.add_heading("What is claimed is:" if key == "CLAIMS" and filing else heading, level=1)
        if key == "DETAILED DESCRIPTION":
            _add_markush(doc, draft, registry)
        if content.strip():
            _add_text(doc, _render(content, registry), draft, registry)
        if key == "EXAMPLES":
            if "{{structure:" not in examples_text:  # structures are not drawn inline in the Examples
                _add_structures(doc, draft, registry)
            if "## Example" not in examples_text:  # procedures are not already part of the Examples
                _add_syntheses(doc, draft, registry)
            _add_activity_tables(doc, draft, registry, categories_only)
        if key == "CLAIMS":
            _add_claims(doc, draft, registry)

    abstract = draft.sections.get("ABSTRACT", "")
    if filing and abstract.strip():
        doc.add_page_break()
        doc.add_heading("Abstract", level=1)
        _add_text(doc, _render(abstract, registry), draft, registry)

    if filing:
        _add_page_numbers(doc)
        doc.save(out)
        return out

    if include_review_notes and draft.issues:
        doc.add_heading("Review notes", level=1)
        for issue in draft.issues:
            p = doc.add_paragraph(style="List Bullet")
            p.add_run(f"[{issue.severity.upper()}] {issue.code}: ").bold = True
            p.add_run(issue.message)
            if issue.refs:
                p.add_run(f" (references: {', '.join(issue.refs)})")

    for add in appendices:
        doc.add_page_break()
        add(doc)

    _add_page_numbers(doc)
    doc.save(out)
    return out


# Alias for callers who prefer the conventional build name.
build_docx = export_docx


def _configure(doc: Document) -> None:
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(11)
    normal.paragraph_format.space_after = Pt(6)
    for style_name in ("Heading 1", "Heading 2"):
        style = doc.styles[style_name]
        style.font.name = "Times New Roman"
        style.font.bold = True
    doc.styles["Heading 1"].font.size = Pt(16)
    doc.styles["Heading 2"].font.size = Pt(13)


def _render(text: str, registry: Any) -> str:
    return render_placeholders(text, registry.numbering,
                              code_to_number=registry.code_to_number()).text


_DRAW_PH = re.compile(r"^\{\{(formula|structure):(.+)\}\}$")
_GROUP_PH = re.compile(r"\{\{group:([^{}]+)\}\}")
_HEADING = re.compile(r"^(#{2,4})\s+(.*)$")


def _inline(text: str) -> str:
    """Inline placeholders that are not pictures: a substituent group is written as its SMILES."""
    return _GROUP_PH.sub(lambda m: m.group(1), text)


def _with_groups(text: str) -> tuple[str, list[tuple[str, str]]]:
    """'{{group:SMILES}}' -> 'group (a)', ... ; returns the text and [(letter, SMILES)] to draw below it."""
    groups: list[tuple[str, str]] = []

    def sub(m: re.Match) -> str:
        letter = chr(ord("a") + len(groups)) if len(groups) < 26 else str(len(groups) + 1)
        groups.append((letter, m.group(1)))
        return f"group ({letter})"

    return _GROUP_PH.sub(sub, text), groups


def _add_paragraph_with_groups(doc: Document, text: str, *, indent: bool = False, prefix: str | None = None) -> None:
    body, groups = _with_groups(text)
    if groups:
        body = body.rstrip(".") + ", as shown below."
    p = doc.add_paragraph()
    if indent or prefix:
        p.paragraph_format.left_indent = Inches(0.25)
    if prefix:
        p.paragraph_format.first_line_indent = Inches(-0.25)
        p.add_run(prefix).bold = True
    _add_formatted_runs(p, body)
    for letter, smi in groups:
        _draw_molecule(doc, smi, f"({letter})", small=True)


def _compound_label(compound: Any, registry: Any) -> str:
    number = registry.numbering.get(compound.id, compound.patent_number) if registry is not None else None
    return f"Compound {number}" if number else f"Compound {compound.id}"


def _draw_placeholder(doc: Document, line: str, draft: PatentDraft | None, registry: Any) -> bool:
    """Draw a ``{{formula:X}}`` / ``{{structure:ID}}`` line. Returns False if the line is not one."""
    m = _DRAW_PH.match(line)
    if not m or draft is None:
        return False
    kind, value = m.groups()
    if kind == "formula":
        if draft.markush and draft.markush.core_smarts:
            _draw_molecule(doc, draft.markush.core_smarts, f"Formula ({value})", markush=True)
        return True
    comp = next((c for c in draft.compounds if c.id == value), None)
    if comp is not None and comp.smiles:
        _draw_molecule(doc, comp.smiles, _compound_label(comp, registry))
    return True


def _add_table(doc: Document, rows: list[str]) -> None:
    cells = [[c.strip() for c in r.strip().strip("|").split("|")] for r in rows]
    cells = [r for r in cells if not all(set(c) <= set("-: ") for c in r)]  # drop the |---| line
    if not cells:
        return
    width = max(len(r) for r in cells)
    table = doc.add_table(rows=0, cols=width)
    table.style = "Table Grid"
    for i, r in enumerate(cells):
        row = table.add_row().cells
        for j in range(width):
            row[j].text = ""
            _add_formatted_runs(row[j].paragraphs[0], _inline(r[j] if j < len(r) else ""))
            if i == 0:
                for run in row[j].paragraphs[0].runs:
                    run.bold = True
    doc.add_paragraph()


def _add_text(doc: Document, text: str, draft: PatentDraft | None = None, registry: Any = None) -> None:
    # Keep paragraph breaks, while turning common chemical notation into true
    # subscript/superscript runs (e.g. R1, C1-6, IC50) rather than flat text.
    # '## Heading' -> Word heading, '| a | b |' -> Word table, '{{formula:I}}' / '{{structure:ID}}' -> picture.
    for block in text.split("\n\n"):
        lines = block.split("\n")
        buf: list[str] = []
        table: list[str] = []

        def flush() -> None:
            if buf:
                _add_paragraph_with_groups(doc, "\n".join(buf))
                buf.clear()
            if table:
                _add_table(doc, table)
                table.clear()

        for line in lines:
            stripped = line.strip()
            h = _HEADING.match(stripped)
            if h:
                flush()
                doc.add_heading(_inline(h.group(2)), level=min(len(h.group(1)), 3))
            elif _DRAW_PH.match(stripped) and draft is not None:
                flush()
                _draw_placeholder(doc, stripped, draft, registry)
            elif stripped.startswith("|") and stripped.endswith("|"):
                if buf:
                    _add_paragraph_with_groups(doc, "\n".join(buf))
                    buf.clear()
                table.append(stripped)
            else:
                if table:
                    flush()
                buf.append(line)
        flush()


def _add_formatted_runs(paragraph, text: str) -> None:
    import re
    # R/X variables, carbon ranges, and common assay numerals. Superscript
    # charges are handled conservatively; ordinary numbers remain untouched.
    tokens = re.split(r"(\b[RX]\d+\b|\bC\d+(?:-\d+|\+)?\b|\b(?:IC|EC|GI|CC)\d+\b)", text)
    for token in tokens:
        if not token:
            continue
        run = paragraph.add_run(token)
        if re.fullmatch(r"[RX]\d+", token):
            # Preserve the R/X glyph and make only its index subscript.
            run.text = token[0]
            idx = paragraph.add_run(token[1:])
            idx.font.subscript = True
        elif re.fullmatch(r"C\d+(?:-\d+|\+)?", token):
            # Carbon count notation is kept readable; subscripting count digits.
            run.text = "C"
            digits = paragraph.add_run(token[1:])
            digits.font.subscript = True
        elif re.fullmatch(r"(?:IC|EC|GI|CC)\d+", token):
            run.text = token[:-2]
            num = paragraph.add_run(token[-2:])
            num.font.subscript = True


def _insert_toc(paragraph) -> None:
    fld = OxmlElement("w:fldSimple")
    fld.set(qn("w:instr"), 'TOC \\o "1-2" \\h \\z \\u')
    paragraph._p.append(fld)
    # Word refreshes this field when opened; set document-level update flag too.
    settings = paragraph.part.document.settings.element
    update = settings.find(qn("w:updateFields"))
    if update is None:
        update = OxmlElement("w:updateFields")
        settings.append(update)
    update.set(qn("w:val"), "true")


def _add_page_numbers(doc: Document) -> None:
    for section in doc.sections:
        p = section.footer.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.add_run("Page ")
        _field(p, "PAGE")


def _field(paragraph, name: str) -> None:
    run = paragraph.add_run()
    begin = OxmlElement("w:fldChar"); begin.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText"); instr.set(qn("xml:space"), "preserve"); instr.text = f" {name} "
    separate = OxmlElement("w:fldChar"); separate.set(qn("w:fldCharType"), "separate")
    text = OxmlElement("w:t"); text.text = "1"
    end = OxmlElement("w:fldChar"); end.set(qn("w:fldCharType"), "end")
    run._r.extend([begin, instr, separate, text, end])


def _add_claims(doc: Document, draft: PatentDraft, registry: Any) -> None:
    for expected, claim in enumerate(draft.claims, start=1):
        lines = _render(claim.text, registry).split("\n")
        _add_paragraph_with_groups(doc, lines[0], prefix=f"{expected}. ")
        for line in lines[1:]:
            if not line.strip():
                continue
            if _draw_placeholder(doc, line.strip(), draft, registry):
                continue
            _add_paragraph_with_groups(doc, line, indent=True)


def _add_markush(doc: Document, draft: PatentDraft, registry: Any = None) -> None:
    spec = draft.markush
    if not spec:
        return
    dd = draft.sections.get("DETAILED DESCRIPTION", "")
    if "{{formula:" not in dd:
        doc.add_heading("Markush formula", level=2)
        if spec.core_smarts:
            _draw_molecule(doc, spec.core_smarts, "Markush core (R-group positions)", markush=True)
    # in the filing copy the 'wherein:' block of the description already defines the variables
    if spec.variables and "wherein:" not in dd:
        doc.add_heading("Substituent definitions", level=2)
        last = len(spec.variables) - 1
        for i, var in enumerate(spec.variables):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Inches(0.25)
            p.paragraph_format.first_line_indent = Inches(-0.25)
            _add_formatted_runs(p, _definition_sentence(var) + ("." if i == last else ";"))


def _add_structures(doc: Document, draft: PatentDraft, registry: Any) -> None:
    if not draft.compounds:
        return
    doc.add_heading("Compound structures", level=2)
    for compound in draft.compounds:
        number = registry.numbering.get(compound.id, compound.patent_number)
        label = f"Compound {number}" if number else f"Compound {compound.id} (number not assigned)"
        if compound.smiles:
            _draw_molecule(doc, compound.smiles, label)
        else:
            doc.add_paragraph(f"{label}: structure unavailable (SMILES missing).")


def _draw_molecule(doc: Document, smiles: str, label: str, *, markush: bool = False, small: bool = False) -> None:
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw
        mol = Chem.MolFromSmiles(smiles) if not markush else _core_mol(smiles)
        if mol is None:
            doc.add_paragraph(f"{label}: structure could not be rendered.")
            return
        if markush:
            # Label dummy atoms as R variables using their atom-map labels where present.
            for atom in mol.GetAtoms():
                if atom.GetAtomicNum() == 0:
                    map_num = atom.GetAtomMapNum()
                    atom.SetProp("atomLabel", f"R{map_num}" if map_num else "R")
        for atom in mol.GetAtoms():  # attachment point of a substituent group
            if not markush and atom.GetAtomicNum() == 0 and not atom.HasProp("atomLabel"):
                atom.SetProp("atomLabel", "*")
        w, h = (360, 220) if small else (420, 260)
        image = Draw.MolToImage(mol, size=(w * 2, h * 2), kekulize=True)
        import io
        stream = io.BytesIO()
        image.save(stream, format="PNG")
        stream.seek(0)
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.add_run().add_picture(stream, width=Inches(3.6 if small else 4.4), height=Inches(2.2 if small else 2.7))
        cap = doc.add_paragraph(label)
        cap.alignment = WD_ALIGN_PARAGRAPH.CENTER
    except Exception as exc:  # rendering warnings should not abort export
        doc.add_paragraph(f"{label}: structure rendering failed ({type(exc).__name__}).")


def _add_syntheses(doc: Document, draft: PatentDraft, registry: Any) -> None:
    if not draft.syntheses:
        return
    doc.add_heading("Synthesis procedures", level=2)
    for record in draft.syntheses:
        label = record.compound_id or record.compound_ref or "Unassigned compound"
        number = registry.numbering.get(label)
        doc.add_heading(f"Compound {number}" if number else str(label), level=2)
        _add_text(doc, _render(record.text, registry))
        if record.yield_pct is not None:
            doc.add_paragraph(f"Yield: {record.yield_pct:g}%")
        if record.analytics:
            doc.add_paragraph("Analytical data: " + "; ".join(f"{k}: {v}" for k, v in record.analytics.items()))


def _add_activity_tables(doc: Document, draft: PatentDraft, registry: Any,
                         categories_only: Sequence[str] = ()) -> None:
    """One table of the measured values: a row per compound, a column per assay. The same assay read from two
    files under slightly different ids ('mda_mb_436_ic50' / 'MDA-MB-436_IC50') is one column."""
    if not draft.results:
        return
    norm = lambda a: re.sub(r"[^a-z0-9]", "", a.lower())  # noqa: E731
    hidden = {norm(a) for a in categories_only}
    # with bins given, the applicant has said which readouts are the activity of the series; everything else
    # read from the input files (PK parameters, doses) stays in the internal draft, not in the filing copy
    wanted = {norm(b.assay_id) for b in draft.activity_bins} if draft.activity_bins else None
    titles: dict[str, str] = {}
    values: dict[tuple[str, str], str] = {}
    for r in draft.results:
        key = norm(r.assay_id)
        if wanted is not None and key not in wanted:
            continue
        titles.setdefault(key, _assay_title(r.assay_id))
        cid = r.compound_id or r.compound_ref or "?"
        rel = "" if r.relation in ("=", None) else r.relation
        val = ("ND" if r.value is None else
               f"{r.value:g}-{r.value_max:g}" if r.relation == "range" else f"{rel}{r.value:g}")
        unit = f" {r.unit}" if r.unit else ""
        cell = f"{val}{unit}" if key not in hidden else (r.category or _category(r, draft) or "—")
        values.setdefault((cid, key), cell)
    if not titles:
        return
    cids = sorted({c for c, _ in values}, key=lambda c: (registry.numbering.get(c, 10**6), str(c)))
    all_hidden = all(k in hidden for k in titles)
    doc.add_heading("Activity of the exemplified compounds" if all_hidden else "Measured activity values", level=2)
    doc.add_paragraph("Table 2. Activity of the exemplified compounds." if all_hidden
                      else "Table 2. Measured activity values of the exemplified compounds.")
    keys = list(titles)
    table = doc.add_table(rows=1, cols=1 + len(keys))
    table.style = "Table Grid"
    for cell, value in zip(table.rows[0].cells, ["Compound No."] + [titles[k] for k in keys]):
        cell.text = ""
        _add_formatted_runs(cell.paragraphs[0], value)
        for run in cell.paragraphs[0].runs:
            run.bold = True
    for cid in cids:
        number = registry.numbering.get(cid)
        cells = table.add_row().cells
        for c, text in zip(cells, [str(number) if number else str(cid)] + [values.get((cid, k), "—") for k in keys]):
            c.text = text
    doc.add_paragraph()

def assay_target(assay_id: str) -> str:
    """Assay label for the text: 'usp1_ic50' -> 'USP1', 'mda_mb_436_ic50' -> 'MDA-MB-436'."""
    title = _assay_title(assay_id)
    head, _, tail = title.rpartition(" ")
    return head if head and re.fullmatch(r"(?:IC|EC|GI|CC)\d+|KI|KD", tail) else title


# targets whose accepted spelling is not simply upper case
_TARGET_SPELLING = {"HERG": "hERG", "USP1 UAF1": "USP1/UAF1", "USP1-UAF1": "USP1/UAF1"}


def _assay_title(assay_id: str) -> str:
    """'usp1_ic50' -> 'USP1 IC50'; 'mda_mb_436_ic50' -> 'MDA-MB-436 IC50'; 'herg_ic50' -> 'hERG IC50'."""
    parts = assay_id.split("_")
    measure = parts[-1].upper() if parts and re.fullmatch(r"(?:ic|ec|gi|cc)\d+|ki|kd", parts[-1], re.I) else None
    target_parts = parts[:-1] if measure else parts
    target = "-".join(target_parts).upper() if any(p.isdigit() for p in target_parts) else " ".join(target_parts).upper()
    target = _TARGET_SPELLING.get(target, target)
    return f"{target} {measure}" if measure else target


def _core_mol(smarts: str):
    """Markush core SMARTS -> plain molecule for drawing (query atoms/bonds would be drawn as '?' and dashes).
    Falls back to the query molecule if the plain one cannot be sanitized."""
    from rdkit import Chem
    q = Chem.MolFromSmarts(smarts)
    if q is None:
        return None
    try:
        rw = Chem.RWMol()
        arom = {a.GetIdx() for b in q.GetBonds() if b.GetBondType() == Chem.BondType.AROMATIC
                for a in (b.GetBeginAtom(), b.GetEndAtom())}
        for a in q.GetAtoms():
            n = Chem.Atom(a.GetAtomicNum())
            n.SetIsAromatic(a.GetIdx() in arom and a.GetAtomicNum() != 0)
            n.SetAtomMapNum(a.GetAtomMapNum())
            n.SetNoImplicit(False)
            rw.AddAtom(n)
        for b in q.GetBonds():
            t = b.GetBondType()
            if t not in (Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE, Chem.BondType.AROMATIC):
                t = Chem.BondType.SINGLE
            rw.AddBond(b.GetBeginAtomIdx(), b.GetEndAtomIdx(), t)
            if t == Chem.BondType.AROMATIC:
                rw.GetBondBetweenAtoms(b.GetBeginAtomIdx(), b.GetEndAtomIdx()).SetIsAromatic(True)
        mol = rw.GetMol()
        Chem.SanitizeMol(mol)
        from rdkit.Chem import AllChem
        AllChem.Compute2DCoords(mol)
        return mol
    except Exception:  # noqa: BLE001 - odd cores: draw the query as before
        return q


def filing_legend_done(draft: PatentDraft) -> bool:
    """The Examples text already carries the activity categories legend (no second legend under the values)."""
    return "Activity categories" in draft.sections.get("EXAMPLES", "")


def _category(result: Any, draft: PatentDraft) -> str | None:
    """Activity category of one value from the run's bins (lower bound inclusive, upper exclusive)."""
    from patentgen.bio.units import to_nM

    v = to_nM(result.value, result.unit)
    if v is None:
        return None
    for b in draft.activity_bins:
        if b.assay_id != result.assay_id:
            continue
        lo, hi = to_nM(b.min, b.unit), to_nM(b.max, b.unit)
        if (lo is None or v >= lo) and (hi is None or v < hi):
            return b.label
    return None


def _definition_sentence(var: Any) -> str:
    """Substituent definition in the style of a granted patent: 'each R1 is independently selected from X, Y,
    and Z' for a variable with several classes, 'R3 is X' for a single one."""
    classes = [_class_phrase(c) for c in (var.classes or []) if c]
    if not classes:
        return f"{var.name} is as defined herein"
    if len(classes) == 1:
        return f"{var.name} is {classes[0]}"
    listed = ", ".join(classes[:-1]) + ", and " + classes[-1]
    return f"each {var.name} is independently selected from {listed}"


def _class_phrase(label: str) -> str:
    """'C11-13 aryl, optionally substituted' -> 'optionally substituted C11-13 aryl' (patent word order)."""
    head, sep, tail = label.rpartition(", ")
    return f"{tail} {head}" if sep and tail.strip().lower() == "optionally substituted" else label
