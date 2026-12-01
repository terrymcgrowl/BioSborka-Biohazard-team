"""B5: minimal Streamlit interface over :func:`patentgen.pipeline.run`.

    streamlit run src/patentgen/ui/app.py

Steps: upload (or demo data) -> parsed data and review queue -> activity bins -> Markush variants with
metrics -> sections -> validation and examiner objections -> DOCX download. The whole state is the
``RunResult`` of one pipeline run, kept in ``st.session_state``; nothing is computed in the UI itself.
"""
from __future__ import annotations

import shutil
import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from patentgen.pipeline import RunResult, parse_bins, run

REPO = Path(__file__).resolve().parents[3]
DEMOS = {
    "set01 WO2023083285 (clean)": REPO / "data/set01_wo2023083285/clean/inputs",
    "set01 WO2023083285 (messy)": REPO / "data/set01_wo2023083285/messy/inputs",
    "set02 ChEMBL3638592 (clean)": REPO / "data/set02_chembl3638592/clean/inputs",
}
DEFAULT_BINS = "usp1_ic50=A: <50; B: 50-1000; C: 1000-10000; D: >=10000"


def _inputs_from_upload(files) -> Path:
    folder = Path(tempfile.mkdtemp(prefix="patentgen-ui-"))
    for f in files:
        (folder / f.name).write_bytes(f.getbuffer())
    return folder


def _sidebar() -> dict:
    st.sidebar.header("Input")
    source = st.sidebar.radio("Source", ["Demo dataset", "Upload files"])
    folder = None
    if source == "Demo dataset":
        folder = DEMOS[st.sidebar.selectbox("Dataset", list(DEMOS))]
        if not folder.exists():
            st.sidebar.error(f"not found: {folder}")
    else:
        files = st.sidebar.file_uploader("SDF, CSV/XLSX, synthesis and protocol texts", accept_multiple_files=True)
        if files:
            folder = _inputs_from_upload(files)
    st.sidebar.header("Options")
    return {
        "folder": folder,
        "bins": st.sidebar.text_area("Activity bins (ASSAY=A: <50; B: ...)", DEFAULT_BINS, height=80),
        "markush": st.sidebar.selectbox("Variant for claim 1", ["narrow", "medium", "broad"], index=1),
        "numbering": st.sidebar.selectbox("Numbering", ["source", "synthesis", "series"]),
        "target": st.sidebar.text_input("Target (method claims)", ""),
        "disease": st.sidebar.text_input("Disease (method claims)", ""),
        "scope": st.sidebar.checkbox("Scope Engine figures (K1-K3, slower)", False),
        "novelty": st.sidebar.checkbox("Novelty radar (offline SureChEMBL)", True),
        "accept": st.sidebar.checkbox("Accept single-candidate review suggestions", False),
    }


def _run(opts: dict) -> RunResult:
    out = Path(tempfile.mkdtemp(prefix="patentgen-out-"))
    bins = parse_bins([b for b in opts["bins"].splitlines() if b.strip()]) if opts["bins"].strip() else []
    return run(opts["folder"], out, bins=bins, markush=opts["markush"], numbering=opts["numbering"],
               accept_suggestions=opts["accept"], target=opts["target"] or None,
               disease=opts["disease"] or None, scope=opts["scope"], novelty=opts["novelty"],
               log=lambda s: None)


def _show(res: RunResult) -> None:
    tabs = st.tabs(["Data", "Activity", "Markush", "SAR", "Sections", "Validation", "Scope", "Export"])

    with tabs[0]:
        st.subheader("Compounds")
        st.dataframe(pd.DataFrame([{"number": c.patent_number, "id": c.id, "smiles": c.smiles,
                                    "codes": ", ".join(c.source_codes), "names": ", ".join(c.names)}
                                   for c in res.draft.compounds]), width="stretch")
        queue = res.report.get("registry", {}).get("review_queue", [])
        st.subheader(f"Review queue ({len(queue)})")
        if queue:
            st.dataframe(pd.DataFrame(queue), width="stretch")
            st.caption("Records whose compound could not be matched automatically. Re-run with "
                       "'Accept single-candidate review suggestions' or fix the source file.")
        else:
            st.success("Every record was matched to a compound.")

    with tabs[1]:
        path = res.outputs.get("activity")
        if path and path.exists():
            st.dataframe(pd.read_csv(path, header=[0, 1], index_col=0), width="stretch")
        else:
            st.info("No activity bins given, so no categories were assigned.")

    with tabs[2]:
        if res.variants is None:
            st.warning("The Markush formula could not be built for this series.")
        else:
            st.dataframe(res.variants.comparison, width="stretch")
            st.text(res.variants.summary)
            st.code(res.variants.specs[res.variant].core_smarts, language="text")
            for name, text in res.variants.specs[res.variant].glossary.items():
                st.write(f"**{name}**: {text}")

    with tabs[3]:
        sar = res.outputs.get("sar_table")
        if sar and sar.exists():
            st.subheader("SAR table (K4)")
            st.dataframe(pd.read_csv(sar), width="stretch")
        fw = res.outputs.get("free_wilson")
        if fw and fw.exists():
            st.subheader("Free-Wilson contributions")
            st.dataframe(pd.read_csv(fw), width="stretch")
            st.caption(f"pIC50 units, + = more active. Fit quality r2={res.report.get('free_wilson', {}).get('r2')}; "
                       "a ranking hint on few compounds, not a predictive model.")
        pairs = res.report.get("cliffs", {}).get("pairs", [])
        if pairs:
            st.subheader("Activity cliffs")
            st.dataframe(pd.DataFrame(pairs), width="stretch")
            st.caption("Near-identical examples with very different activity: do not generalise those positions.")
        nov = res.report.get("novelty")
        if nov:
            st.subheader("Novelty radar (offline)")
            st.json(nov)
            st.caption("Bloom-filter lookup of scaffolds in SureChEMBL. A hint for a prior-art search, "
                       "not a patent search and not a novelty opinion.")
        if not (sar and sar.exists()) and not pairs and not nov:
            st.info("Give activity bins in the sidebar to get the SAR ladder and the activity cliffs.")

    with tabs[4]:
        for key in ("SUMMARY", "DETAILED DESCRIPTION", "EXAMPLES"):
            with st.expander(key.title(), expanded=False):
                st.text(res.draft.sections.get(key, "(empty)"))
        claims = res.outputs.get("claims")
        tree = res.outputs.get("claims_tree")
        if tree and tree.exists():
            st.image(str(tree))
        st.subheader("Claims")
        st.text(claims.read_text("utf-8") if claims and claims.exists() else "(none)")

    with tabs[5]:
        issues = pd.DataFrame([{"severity": i.severity, "code": i.code, "message": i.message,
                                "refs": ", ".join(i.refs)} for i in res.issues])
        counts = issues["severity"].value_counts().to_dict() if not issues.empty else {}
        st.write(f"errors: {counts.get('error', 0)}, warnings: {counts.get('warning', 0)}, "
                 f"info: {counts.get('info', 0)}")
        st.dataframe(issues, width="stretch")
        md = res.outputs.get("examiner_objections")
        if md and md.exists():
            with st.expander("Examiner Objections (drafting aid)"):
                st.markdown(md.read_text("utf-8"))

    with tabs[6]:
        if "scope_map" in res.outputs:
            st.image(str(res.outputs["scope_map"]))
            st.image(str(res.outputs["scope_curve"]))
            st.json(res.report.get("scope", {}))
            st.caption("Internal heuristics for drafting decisions, not a legal assessment.")
        else:
            st.info("Enable 'Scope Engine figures' in the sidebar and re-run.")

    with tabs[7]:
        docx = res.outputs.get("docx")
        if docx and docx.exists():
            st.download_button("Download draft.docx", docx.read_bytes(), file_name="draft.docx",
                               mime="application/vnd.openxmlformats-officedocument.wordprocessingml.document")
        for key in ("claims", "sar_table", "activity", "markush_comparison", "report", "examiner_objections"):
            p = res.outputs.get(key)
            if p and p.exists():
                st.download_button(f"Download {p.name}", p.read_bytes(), file_name=p.name, key=f"dl-{key}")


def main() -> None:
    st.set_page_config(page_title="patentgen", layout="wide")
    st.title("patentgen: draft patent application")
    opts = _sidebar()
    if st.sidebar.button("Run", type="primary", disabled=opts["folder"] is None):
        with st.spinner("Running the pipeline..."):
            try:
                st.session_state["result"] = _run(opts)
            except Exception as exc:  # noqa: BLE001 - show the failure instead of a stack trace page
                st.session_state.pop("result", None)
                st.error(f"{type(exc).__name__}: {exc}")
    res = st.session_state.get("result")
    if res is None:
        st.info("Pick a demo dataset or upload files in the sidebar, then press Run.")
        return
    cols = st.columns(4)
    cols[0].metric("Compounds", len(res.draft.compounds))
    cols[1].metric("Review queue", res.unmatched)
    cols[2].metric("Claims", len(res.draft.claims))
    cols[3].metric("Errors", sum(1 for i in res.issues if i.severity == "error"))
    _show(res)


def cleanup(res: RunResult) -> None:
    """Remove the temporary output folder of a run (the UI keeps only the last one)."""
    docx = res.outputs.get("docx")
    if docx:
        shutil.rmtree(docx.parent, ignore_errors=True)


main()
