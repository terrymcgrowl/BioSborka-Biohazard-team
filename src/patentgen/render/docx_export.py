"""Editable DOCX export for :class:`PatentDraft`.

Placeholder substitution is intentionally performed here, at the final rendering step.
"""
from __future__ import annotations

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
) -> Path:
    """Build and save an editable patent draft DOCX.

    ``registry`` is the compound Registry used by the pipeline. It must expose
    ``numbering`` and ``code_to_number()``; placeholders are rendered only here.
    ``appendices``: callables ``f(doc)`` that append their own section at the end (e.g.
    ``lambda d: redteam.add_docx_section(d, report)``), called in order after Review notes.
    """
    out = Path(output_path)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc = Document()
    _configure(doc)
    patent_title = title or draft.title or "Patent application draft"

    # Title page
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(130)
    run = p.add_run(patent_title)
    run.bold = True
    run.font.size = Pt(24)
    p = doc.add_paragraph("Editable patent application draft")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.runs[0].font.size = Pt(14)
    p = doc.add_paragraph(f"Compounds: {len(draft.compounds)}")
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    doc.add_page_break()

    doc.add_heading("Table of Contents", level=1)
    _insert_toc(doc.add_paragraph())
    doc.add_page_break()

    # Patent sections in stable order
    section_order = [("SUMMARY", "Summary"), ("DETAILED DESCRIPTION", "Detailed Description"),
                     ("EXAMPLES", "Examples"), ("CLAIMS", "Claims")]
    for key, heading in section_order:
        doc.add_heading(heading, level=1)
        content = draft.sections.get(key, "")
        if key == "DETAILED DESCRIPTION":
            _add_markush(doc, draft)
        if content.strip():
            _add_text(doc, _render(content, registry))
        if key == "EXAMPLES":
            _add_structures(doc, draft, registry)
            _add_syntheses(doc, draft, registry)
            _add_activity_tables(doc, draft, registry)
        if key == "CLAIMS":
            _add_claims(doc, draft, registry)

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


def _add_text(doc: Document, text: str) -> None:
    # Keep paragraph breaks, while turning common chemical notation into true
    # subscript/superscript runs (e.g. R1, C1-6, IC50) rather than flat text.
    for block in text.split("\n\n"):
        p = doc.add_paragraph()
        _add_formatted_runs(p, block)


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
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.25)
        p.add_run(f"{expected}. ").bold = True
        _add_formatted_runs(p, _render(claim.text, registry))


def _add_markush(doc: Document, draft: PatentDraft) -> None:
    spec = draft.markush
    if not spec:
        return
    doc.add_heading("Markush formula", level=2)
    if spec.core_smarts:
        _draw_molecule(doc, spec.core_smarts, "Markush core (R-group positions)", markush=True)
    if spec.variables:
        doc.add_heading("Substituent definitions", level=2)
        for var in spec.variables:
            classes = ", ".join(var.classes) if var.classes else "not specified"
            p = doc.add_paragraph()
            p.add_run(f"{var.name}: ").bold = True
            p.add_run(classes)
            if var.description:
                p.add_run(f". {var.description}")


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


def _draw_molecule(doc: Document, smiles: str, label: str, *, markush: bool = False) -> None:
    try:
        from rdkit import Chem
        from rdkit.Chem import Draw
        mol = Chem.MolFromSmiles(smiles) if not markush else Chem.MolFromSmarts(smiles)
        if mol is None:
            doc.add_paragraph(f"{label}: structure could not be rendered.")
            return
        if markush:
            # Label dummy atoms as R variables using their atom-map labels where present.
            for atom in mol.GetAtoms():
                if atom.GetAtomicNum() == 0:
                    map_num = atom.GetAtomMapNum()
                    atom.SetProp("atomLabel", f"R{map_num}" if map_num else "R")
        image = Draw.MolToImage(mol, size=(420, 260), kekulize=True)
        import io
        stream = io.BytesIO()
        image.save(stream, format="PNG")
        stream.seek(0)
        p = doc.add_paragraph()
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p.add_run().add_picture(stream, width=Inches(4.4), height=Inches(2.7))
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


def _add_activity_tables(doc: Document, draft: PatentDraft, registry: Any) -> None:
    if not draft.results:
        return
    grouped: dict[str, list] = defaultdict(list)
    for result in draft.results:
        grouped[result.assay_id].append(result)
    bin_map: dict[str, list] = defaultdict(list)
    for activity_bin in draft.activity_bins:
        bin_map[activity_bin.assay_id].append(activity_bin)
    doc.add_heading("Biological activity", level=2)
    for assay, rows in grouped.items():
        doc.add_heading(assay, level=2)
        table = doc.add_table(rows=1, cols=4)
        table.style = "Table Grid"
        headers = ["Compound", "Result", "Category", "Replicates"]
        for cell, value in zip(table.rows[0].cells, headers):
            cell.text = value
        for r in rows:
            cid = r.compound_id or r.compound_ref or "?"
            number = registry.numbering.get(cid)
            comp_label = str(number) if number else str(cid)
            val = "ND" if r.value is None else f"{r.relation}{r.value:g}" + (f"-{r.value_max:g}" if r.relation == "range" else "") + f" {r.unit or ''}"
            cells = table.add_row().cells
            for c, text in zip(cells, [comp_label, val.strip(), r.category or "—", str(r.n_replicates or "—")]):
                c.text = text
        if bin_map.get(assay):
            doc.add_paragraph("Activity legend:")
            for b in bin_map[assay]:
                interval = (f"< {b.max:g} {b.unit}" if b.min is None else
                           f"≥ {b.min:g} {b.unit}" if b.max is None else
                           f"{b.min:g}–{b.max:g} {b.unit}")
                doc.add_paragraph(f"{b.label}: {interval}", style="List Bullet")
