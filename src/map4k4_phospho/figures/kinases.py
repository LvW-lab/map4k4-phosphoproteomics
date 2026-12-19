"""Kinase motif enrichment figure (manuscript Figure 5C).

One panel per comparison: enrichment of each kinase's motif among phosphosites
going down (x) against sites going up (y), as -log10 P of the one-sided Fisher
test. A kinase in the upper-right compartment is enriched in both directions.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from matplotlib.lines import Line2D

from .style import (
    BOTH_DIRECTIONS,
    COMPARISON_LABEL,
    COMPARISON_ORDER,
    DOWN,
    NOT_SIGNIFICANT,
    UP,
    kinase_name,
)

try:  # optional: nicer label placement where labels would collide
    from adjustText import adjust_text
except ImportError:  # pragma: no cover
    adjust_text = None

MAP4K4 = "HGK"
UNLABELLED = ["TNIK", "MINK"]  # paralogues: drawn, but not labelled (identical motifs)


def up_down_scatter(
    dpa: dict[str, pd.DataFrame],
    kinome: pd.DataFrame,
    fv,
    out_dir,
    fdr_cut: float = 0.1,
    figsize: tuple[float, float] = (8, 2.5),
    n_labels: int = 4,
) -> None:
    """Figure 5C. ``dpa`` maps a comparison to its motif-enrichment table."""
    comparisons = [c for c in COMPARISON_ORDER if c in dpa]
    p_line = -np.log10(0.05)
    ste = set(kinome.index[kinome["FAMILY"] == "STE"])

    fig, axes = plt.subplots(1, len(comparisons), figsize=figsize)
    axes = np.atleast_1d(axes)
    for ax, t in zip(axes, comparisons):
        r = dpa[t]
        x = -np.log10(r.p_down.clip(lower=1e-300))
        y = -np.log10(r.p_up.clip(lower=1e-300))
        both = (r.p_up < 0.05) & (r.p_down < 0.05)
        sig_up = (r.fdr_up < fdr_cut) & ~both
        sig_down = (r.fdr_down < fdr_cut) & ~both
        colour = pd.Series(
            np.select([both, sig_up, sig_down], [BOTH_DIRECTIONS, UP, DOWN], NOT_SIGNIFICANT), index=r.index
        )
        highlighted = both | sig_up | sig_down
        is_ste = r.index.isin(ste)
        is_map4k4 = r.index == MAP4K4
        xl, yl = x.max() * 1.1, y.max() * 1.12

        for line in (ax.axhline, ax.axvline):  # P = 0.05 in each direction
            line(p_line, c="#555555", ls="--", lw=0.8, zorder=0)
        for marker, shape_sel, scale in [("o", ~is_ste, 1.0), ("^", is_ste & ~is_map4k4, 1.6)]:
            for sig_sel, size, lw, z in [(~highlighted.values, 12, 0.25, 2), (highlighted.values, 22, 0.4, 3)]:
                m = shape_sel & sig_sel
                ax.scatter(x[m], y[m], s=size * scale, marker=marker, c=colour[m],
                           edgecolors="k", linewidths=lw, zorder=z)
        ax.scatter(x[is_map4k4], y[is_map4k4], s=110, marker="^", c=colour[is_map4k4],
                   edgecolors="k", linewidths=1.1, zorder=5)

        style = lambda k: dict(  # noqa: E731 - small local helper
            fontsize=8.5 if k == MAP4K4 else 7.5,
            fontweight="bold" if k == MAP4K4 else None,
            zorder=6,
        )
        skip = r.index.isin(UNLABELLED)
        up_lab = list(y[sig_up & ~skip].nlargest(n_labels).index) + ([MAP4K4] if sig_up[MAP4K4] else [])
        down_lab = list(x[sig_down & ~skip].nlargest(n_labels).index) + ([MAP4K4] if sig_down[MAP4K4] else [])
        up_lab, down_lab = list(dict.fromkeys(up_lab)), list(dict.fromkeys(down_lab))
        other = [
            k
            for k in dict.fromkeys(list((x + y)[both & ~skip].nlargest(n_labels).index) + [MAP4K4])
            if k not in up_lab + down_lab
        ]

        step = 0.062 * yl
        prev = None
        for k in sorted(up_lab, key=lambda k: -y[k]):  # labels right of the points, top down
            ty = y[k] if prev is None else min(y[k], prev - step)
            prev = ty
            tx = x[k] + 0.05 * xl
            ax.plot([x[k], tx - 0.01 * xl], [y[k], ty], c="#555555", lw=0.5, zorder=4)
            ax.text(tx, ty, kinase_name(k), ha="left", va="center", **style(k))
        for i, k in enumerate(sorted(down_lab, key=lambda k: x[k])):  # staircase above the x axis
            ty = 0.12 * yl + i * step
            ha = "right" if x[k] > 0.75 * xl else "center"
            ax.plot([x[k], x[k]], [y[k], ty - 0.025 * yl], c="#555555", lw=0.5, zorder=4)
            ax.text(x[k], ty, kinase_name(k), ha=ha, va="bottom", **style(k))
        texts = [ax.text(x[k], y[k], kinase_name(k), **style(k)) for k in other]

        ax.set_xlim(-0.03 * xl, xl)
        ax.set_ylim(-0.04 * yl, yl)
        ax.set_title(COMPARISON_LABEL[t], fontsize=11, fontweight="bold")
        ax.set_xlabel("−log10 P, sites going DOWN", fontsize=11)
        ax.tick_params(labelsize=9.5)
        sns.despine(ax=ax)
        if texts and adjust_text is not None:
            adjust_text(texts, x=x.values, y=y.values, ax=ax, expand=(1.5, 1.9),
                        arrowprops=dict(arrowstyle="-", color="#555555", lw=0.5))

    axes[0].set_ylabel("−log10 P, sites going UP", fontsize=11)
    dot = lambda c, l, mk="o", ms=6: Line2D(  # noqa: E731
        [], [], marker=mk, ls="", markerfacecolor=c, markeredgecolor="k", markersize=ms, label=l
    )
    handles = [
        dot(UP, f"up, FDR < {fdr_cut}"), dot(DOWN, f"down, FDR < {fdr_cut}"),
        dot(BOTH_DIRECTIONS, "P < 0.05 up and down"), dot(NOT_SIGNIFICANT, "not significant"),
        dot("white", "STE family", "^", 7), dot("white", "other families", "o", 6),
        dot("white", "MAP4K4", "^", 10),
    ]
    plt.tight_layout()
    fig.legend(handles=handles, loc="center left", bbox_to_anchor=(1.0, 0.5), frameon=False, fontsize=9)
    fig.suptitle("Kinase motif enrichment among sites going up vs down", y=1.04, fontsize=13)

    fv.captions["kinase_updown_scatter"] = (
        "Kinase motif enrichment for all Ser/Thr kinases (Kinase Library, Johnson et al. 2023) among phosphosites that "
        "decreased (x) or increased (y) in each comparison. A site was assigned to a kinase when that kinase ranked "
        "among the kinases whose motifs best match the site; enrichment was tested among regulated versus unregulated "
        f"sites (one-sided Fisher's exact test). Dashed lines, P = 0.05. Red and blue, FDR < {fdr_cut} among increased "
        "and decreased sites; green, P < 0.05 in both directions; grey, not significant. Triangles, STE-family kinases; "
        "circles, other families; large triangle, MAP4K4. The paralogues TNIK and MINK1 are drawn but not labelled, "
        "because their motifs cannot be distinguished from MAP4K4's. Each panel has its own axis scales."
    )
    fv.save(out_dir / "kinase_updown_scatter.pdf", fig=fig)
