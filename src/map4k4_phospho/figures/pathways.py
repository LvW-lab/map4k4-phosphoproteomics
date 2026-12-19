"""Reactome pathway enrichment figure (manuscript Figure 5B).

Dot plot of the union of the top terms of each comparison. Dot size and colour
both show -log10 FDR, capped for display because the KO Rho terms reach ~20.
"""

from __future__ import annotations

import textwrap

import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
import matplotlib.pyplot as plt

from .style import COMPARISON_LABEL, COMPARISON_ORDER, fdr_colormap

MAX_LABEL = 44


def _wrap(t: str, width: int = MAX_LABEL) -> str:
    return "\n".join(textwrap.wrap(t, width)) if len(t) > width else t


def prepare(enrichment: pd.DataFrame, direction: str, library: str = "REACTOME") -> pd.DataFrame:
    """Rows of one direction, with -log10 FDR and the comparison name."""
    d = enrichment[
        (enrichment.Gene_set == library)
        & (enrichment.compartment.str.endswith(f"_{direction}"))
    ].copy()
    d["comparison"] = d.compartment.str.rsplit("_", n=1).str[0]
    d["mlog10FDR"] = -np.log10(d.FDR_all_terms.clip(lower=1e-300))
    return d


def union_matrix(d: pd.DataFrame, top_n: int) -> pd.DataFrame:
    """Terms x comparisons matrix of -log10 FDR for the union of the top terms."""
    comparisons = [c for c in COMPARISON_ORDER if c in set(d.comparison)]
    terms: list[str] = []
    for comp in comparisons:
        top = d[d.comparison == comp].sort_values(["P-value", "FDR_all_terms"]).head(top_n)
        terms += [t for t in top.Term if t not in terms]
    m = (
        d.pivot_table(index="Term", columns="comparison", values="mlog10FDR", aggfunc="max")
        .reindex(index=terms, columns=comparisons)
        .fillna(0)
        .clip(lower=0)
        + 0.0  # FDR = 1 gives -0.0
    )
    best = m.idxmax(axis=1)
    order = sorted(terms, key=lambda t: (comparisons.index(best[t]), -m.loc[t].max()))
    return m.loc[order]


def dot_plot(
    enrichment: pd.DataFrame,
    direction: str,
    fv,
    out_dir,
    top_n: int = 5,
    cap: float = 6,
    library: str = "REACTOME",
) -> None:
    """Figure 5B (``direction='down'``) and its counterpart for increased sites."""
    d = prepare(enrichment, direction, library)
    if d.empty:
        print(f"  no {library} results for sites going {direction} - skipped")
        return
    m = union_matrix(d, top_n)
    cmap = fdr_colormap(cap)
    sig10 = -np.log10(0.1)
    smin, srange = 15, 330

    fig, ax = plt.subplots(figsize=(7.5, 0.34 * len(m) + 2))
    yy, xx = np.meshgrid(np.arange(len(m)), np.arange(m.shape[1]), indexing="ij")
    v = m.values
    size = smin + srange * np.clip(v / cap, 0, 1)
    sc = ax.scatter(
        xx.ravel(), yy.ravel(),
        s=np.where(v.ravel() > 0, size.ravel(), 0),
        c=np.clip(v.ravel(), 0, cap), cmap=cmap, vmin=0, vmax=cap,
        edgecolors="k", linewidths=0.5, zorder=3,
    )
    ax.set_xticks(range(m.shape[1]))
    ax.set_xticklabels([COMPARISON_LABEL[c] for c in m.columns], rotation=30, ha="right", rotation_mode="anchor")
    ax.set_yticks(range(len(m)))
    ax.set_yticklabels([_wrap(t) for t in m.index], fontsize=8)
    ax.set_xlim(-0.6, m.shape[1] - 0.4)
    ax.set_ylim(len(m) - 0.5, -0.5)
    if "KO" in m.columns:  # separator between the two experiments
        ax.axvline(list(m.columns).index("KO") - 0.5, c="#999999", lw=0.8, ls=":")
    ax.grid(True, color="#eeeeee", lw=0.6)
    ax.set_axisbelow(True)

    cax = ax.inset_axes([1.12, 0.0, 0.05, 0.3])
    cb = fig.colorbar(sc, cax=cax, extend="max")
    cb.set_label(f"−log10 FDR (colour capped at {cap:g})")
    cb.set_ticks([0, sig10, 3, cap])
    cb.set_ticklabels(["0", "1 (FDR 0.1)", "3", f"≥{cap:g}"])
    cb.ax.axhline(sig10, c="k", lw=0.8)

    handles = [
        Line2D([], [], marker="o", ls="", markerfacecolor="#888888", markeredgecolor="k", markeredgewidth=0.5,
               markersize=np.sqrt(smin + srange * r / cap), label=f"≥{r:g}" if r == cap else f"{r:g}")
        for r in (sig10, 3, cap)
    ]
    ax.legend(handles=handles, title="−log10 FDR", loc="upper left", bbox_to_anchor=(1.05, 1),
              frameon=False, labelspacing=1.2, fontsize=8)
    ax.set_title(
        f"Reactome, sites going {direction.upper()}: union of the top {top_n} terms\n"
        f"genome-wide background",
        fontsize=10,
    )
    plt.tight_layout()
    fv.captions[f"reactome_dotplot_{direction}"] = (
        f"Reactome pathways enriched among phosphoproteins with at least one phosphosite "
        f"{'decreased' if direction == 'down' else 'increased'} after MAP4K4 inhibition (5 min, 1 h) or in MAP4K4 KO "
        f"cells. The panel shows the union of the top {top_n} pathways per comparison (Enrichr, genome-wide background, "
        f"Benjamini-Hochberg FDR over all tested terms). Dot size and colour show −log10 FDR, capped at {cap:g}; grey "
        f"dots, FDR ≥ 0.1; no dot, no regulated protein in the pathway. The dotted line separates the inhibitor time "
        f"course from the KO clone (separate experiments)."
    )
    fv.save(out_dir / f"reactome_dotplot_{direction}.pdf", fig=fig)
    m.to_csv(out_dir / f"reactome_top{top_n}_union_mlog10FDR_{direction}.tsv", sep="\t")
