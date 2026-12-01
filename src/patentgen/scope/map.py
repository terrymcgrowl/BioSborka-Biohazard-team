"""K2: chemical space map and the scope-versus-support curve (matplotlib, optional dev dependency).

``plot_scope_map`` draws a PCA of Morgan fingerprints: the examples as large markers coloured by activity
category, the sampled in-scope molecules as small points coloured by their distance to the nearest example.
``plot_scope_curve`` draws the slider (K1) as log10 space size against far-zone share with the knee marked.
``add_docx_figures`` puts both figures with captions into an open DOCX (the 'Review notes' appendix).
Both are internal heuristics for drafting decisions, not a legal assessment.
"""
from __future__ import annotations

from pathlib import Path
from typing import Any, Mapping, Sequence

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from rdkit import Chem  # noqa: E402
from sklearn.decomposition import PCA  # noqa: E402

from patentgen.scope import metrics as met  # noqa: E402

DPI = 300
CATEGORY_COLORS = ("#1b7837", "#4393c3", "#f4a582", "#b2182b", "#762a83", "#777777")
DISCLAIMER = ("Internal heuristic for drafting decisions (structure similarity), not a legal assessment of "
              "validity or infringement.")


def categories_from_binning(binning: Any, bins: Sequence[Any] = (), assay: str | None = None) -> dict[str, str]:
    """``{compound id: category}`` from a ``bio.binning.BinningResult`` (first assay of ``bins`` by default)."""
    if binning is None:
        return {}
    assay = assay or (bins[0].assay_id if bins else None)
    out: dict[str, str] = {}
    for (compound, assay_id), cell in getattr(binning, "cells", {}).items():
        if assay is not None and assay_id != assay:
            continue
        if cell.category:
            out[compound] = cell.category
    return out


def _mols(smiles: Sequence[str]) -> tuple[list[Chem.Mol], list[int]]:
    mols, keep = [], []
    for i, s in enumerate(smiles):
        m = Chem.MolFromSmiles(s) if s else None
        if m is not None:
            mols.append(m)
            keep.append(i)
    return mols, keep


def plot_scope_map(example_smiles: Sequence[str], sampled_smiles: Sequence[str], categories: Mapping[str, str],
                   out_png: str | Path, *, ids: Sequence[str] | None = None, title: str = "Chemical space of the claim scope",
                   max_sampled: int = 2000) -> Path:
    """PCA map of examples and sampled in-scope molecules. Returns the PNG path."""
    out = Path(out_png)
    out.parent.mkdir(parents=True, exist_ok=True)
    ex_mols, ex_keep = _mols(example_smiles)
    sa_mols, _ = _mols(list(sampled_smiles)[:max_sampled])
    if not ex_mols:
        raise ValueError("plot_scope_map needs at least one example with a structure")
    ex_ids = [ids[i] if ids is not None else str(i + 1) for i in ex_keep]
    ex_fps = np.array([list(fp) for fp in met.fingerprints(ex_mols)], dtype=float)
    sa_fps = np.array([list(fp) for fp in met.fingerprints(sa_mols)], dtype=float) if sa_mols else np.empty((0, 2048))
    allfps = np.vstack([ex_fps, sa_fps]) if len(sa_fps) else ex_fps
    pca = PCA(n_components=2, random_state=0).fit(allfps)
    ex_xy = pca.transform(ex_fps)
    sa_xy = pca.transform(sa_fps) if len(sa_fps) else np.empty((0, 2))
    sims = met.max_similarities(sa_mols, ex_mols) if sa_mols else []

    fig, ax = plt.subplots(figsize=(7.5, 5.5))
    if len(sa_xy):
        sc = ax.scatter(sa_xy[:, 0], sa_xy[:, 1], c=[1 - s for s in sims], cmap="RdYlGn_r", s=12, alpha=0.65,
                        vmin=0, vmax=1, linewidths=0, label=f"sampled in scope (n={len(sa_xy)})")
        cb = fig.colorbar(sc, ax=ax)
        cb.set_label("distance to the nearest example (1 - max Tanimoto)")
    cats = sorted({categories.get(i, "no category") for i in ex_ids})
    for cat, color in zip(cats, CATEGORY_COLORS):
        idx = [j for j, cid in enumerate(ex_ids) if categories.get(cid, "no category") == cat]
        ax.scatter(ex_xy[idx, 0], ex_xy[idx, 1], s=130, marker="o", edgecolor="black", linewidths=0.8,
                   facecolor=color, label=f"example, category {cat}" if cat != "no category" else "example")
    var = pca.explained_variance_ratio_
    ax.set_xlabel(f"PC1 / structure similarity ({var[0]:.0%} of variance)")
    ax.set_ylabel(f"PC2 / structure similarity ({var[1]:.0%} of variance)")
    ax.set_title(title)
    ax.legend(loc="best", fontsize=8, framealpha=0.9)
    fig.text(0.01, 0.01, DISCLAIMER, fontsize=6.5, color="#555555")
    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    return out


def plot_scope_curve(slider_result: Any, out_png: str | Path,
                     title: str = "Scope versus support (Scope Slider)") -> Path:
    """log10 space size against far-zone share for every slider step, with the knee marked."""
    out = Path(out_png)
    out.parent.mkdir(parents=True, exist_ok=True)
    df = slider_result.table if hasattr(slider_result, "table") else slider_result
    fig, ax = plt.subplots(figsize=(7.0, 5.0))
    ax.plot(df["log10_size"], df["far_zone_share"], "-o", color="#2166ac")
    for step, row in df.iterrows():
        ax.annotate(f"{step}: {row['generalized']}", (row["log10_size"], row["far_zone_share"]),
                    textcoords="offset points", xytext=(6, 5), fontsize=7)
    knee = getattr(slider_result, "knee", None)
    if knee is not None and knee in df.index:
        k = df.loc[knee]
        ax.scatter([k["log10_size"]], [k["far_zone_share"]], s=200, facecolor="none", edgecolor="#b2182b",
                   linewidths=2, label=f"knee: step {knee} ({k['generalized']})")
        ax.legend(loc="best", fontsize=8)
    ax.set_xlabel("log10 of the estimated number of covered compounds")
    ax.set_ylabel(f"far zone share (max Tanimoto < {met.FAR_ZONE_THRESHOLD})")
    ax.set_title(title)
    ax.grid(alpha=0.3)
    fig.text(0.01, 0.01, DISCLAIMER, fontsize=6.5, color="#555555")
    fig.tight_layout()
    fig.savefig(out, dpi=DPI)
    plt.close(fig)
    return out


def add_docx_figures(doc: Any, scope_map: str | Path | None, scope_curve: str | Path | None, *,
                     holdout_text: str | None = None, slider_text: str | None = None,
                     heading_level: int = 1) -> None:
    """Append a 'Scope analysis' appendix with both figures and their captions to an open python-docx Document."""
    from docx.shared import Inches

    doc.add_heading("Scope analysis (internal heuristics)", level=heading_level)
    doc.add_paragraph().add_run(DISCLAIMER).italic = True
    for path, caption in ((scope_map, "Figure: chemical space of the examples and of the claimed scope "
                                      "(PCA of Morgan fingerprints; colour = distance to the nearest example)."),
                          (scope_curve, "Figure: scope versus support across the Scope Slider steps; "
                                        "the circle marks the best trade-off (knee).")):
        if path and Path(path).exists():
            doc.add_picture(str(path), width=Inches(6.0))
            doc.add_paragraph(caption)
    for text in (slider_text, holdout_text):
        if text:
            doc.add_paragraph(text)
