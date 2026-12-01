"""Claim dependency tree as a PNG: which claim narrows which (independent claims are the roots).

A reviewer sees in one picture how deep the ladder goes and which claims hang off claim 1. Dependencies
come from ``Claim.depends_on``, else from the opening phrase of the claim text ("The compound of claim 3").
Drawn with matplotlib only (no graphviz); the figure is a reading aid, not part of the application.
"""
from __future__ import annotations

import re
from typing import Mapping, Sequence

from patentgen.models import Claim

__all__ = ["parents", "plot_claims_tree"]

_DEP = re.compile(r"^\s*(?:the|a)\b[^.]*?\bclaim\s+(\d+)", re.I)


def parents(claims: Sequence[Claim]) -> dict[int, int | None]:
    """claim number -> the claim it depends on (None = independent)."""
    out: dict[int, int | None] = {}
    for c in claims:
        m = _DEP.match(c.text)
        p = c.depends_on[0] if len(c.depends_on) == 1 else (int(m.group(1)) if m else None)
        out[c.number] = p if p is not None and p != c.number and p in {x.number for x in claims} else None
    return out


def _depth(num: int, par: Mapping[int, int | None], seen: set[int] | None = None) -> int:
    seen = seen or set()
    p = par.get(num)
    return 0 if p is None or p in seen else 1 + _depth(p, par, seen | {num})


def plot_claims_tree(claims: Sequence[Claim], path, *, width: float = 7.0):
    """Write the tree to `path` and return it. Needs matplotlib (dev extra)."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    par = parents(claims)
    order = [c.number for c in claims]
    rows = {n: i for i, n in enumerate(order)}
    fig, ax = plt.subplots(figsize=(width, max(2.0, 0.42 * len(order) + 0.6)))
    for c in claims:
        x, y = _depth(c.number, par), -rows[c.number]
        head = re.sub(r"\s+", " ", c.text).strip()
        label = f"{c.number}. " + (head[:70] + "..." if len(head) > 70 else head)
        ax.text(x + 0.12, y, label, va="center", fontsize=8)
        ax.plot([x], [y], "o", color="#1f77b4", markersize=6)
        p = par.get(c.number)
        if p is not None and p in rows:
            ax.plot([_depth(p, par), x], [-rows[p], y], "-", color="#999999", linewidth=1, zorder=0)
    ax.set_xlim(-0.3, max(_depth(n, par) for n in order) + 4.2)
    ax.set_ylim(-len(order) + 0.5, 0.6)
    ax.axis("off")
    ax.set_title("Claim dependency tree", fontsize=10, loc="left")
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)
    return path
