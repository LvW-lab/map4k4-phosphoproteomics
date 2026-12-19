"""Supplementary figure: validation of the KO and of the kinase motif analysis.

(A) intensities of all MAP4K4 phosphosites in WT and KO, (B) kinases ranked by
enrichment score among decreased sites, (C) percentage of MAP4K4-motif sites among
decreased / unchanged / increased sites, (D) PAK-family motifs among increased sites.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.gridspec import GridSpecFromSubplotSpec
from matplotlib.patches import Patch

from . import style

PAKS = ["PAK1", "PAK2", "PAK3", "PAK4", "PAK5", "PAK6"]
MAP4K4_MATRICES = ("HGK", "TNIK", "MINK")  # bold in panel B: MAP4K4 and its paralogues
ORDER = ["KO", "1h", "5min"]  # KO first, as in the results text


def _letter(ax, letter: str, dx: float = -0.12) -> None:
    ax.text(dx, 1.06, letter, transform=ax.transAxes, fontsize=15, fontweight="bold",
            va="bottom", ha="right")


def _panel_a(ax, sites: pd.DataFrame, groups: pd.Series, control: str, treatment: str,
             imputed_below: float) -> None:
    """MAP4K4's own phosphosites: all of them drop to background in the KO clone."""
    m = sites.copy()
    m.index = [s.split("-", 1)[-1] for s in m.index]
    m = m.loc[sorted(m.index, key=lambda s: int(s[1:]))]
    rng = np.random.default_rng(0)
    for j, site in enumerate(m.index):
        for group, off, colour in [(control, -0.18, "#bdbdbd"), (treatment, 0.18, "#4d4d4d")]:
            v = m.loc[site, groups[groups == group].index].values.astype(float)
            ax.scatter(j + off + rng.uniform(-0.05, 0.05, len(v)), v, s=28, c=colour,
                       edgecolors="k", linewidths=0.5, zorder=3, label=group if j == 0 else None)
            ax.plot([j + off - 0.1, j + off + 0.1], [v.mean()] * 2, c="k", lw=1.2, zorder=4)
    ax.axhline(imputed_below, c="k", ls="--", lw=0.8)
    ax.text(len(m) - 0.5, imputed_below + 0.2, "imputation level", ha="right", va="bottom",
            fontsize=8, color="#555555")
    ax.set_xticks(range(len(m)))
    ax.set_xticklabels(m.index, fontsize=9)
    ax.set(xlabel="MAP4K4 phosphosite", ylabel="log2 intensity",
           title="MAP4K4 phosphosites, KO clone vs WT")
    ax.set_xlim(-0.6, len(m) - 0.4)
    ax.legend(frameon=False, fontsize=8, loc="upper right", bbox_to_anchor=(1, 0.95))
    sns.despine(ax=ax)


def _panel_b(axes, dpa: dict, top_n: int, fdr_cut: float) -> None:
    """Kinases ranked by enrichment score (log2 frequency factor x -log10 P)."""
    for ax, contrast in zip(axes, ORDER):
        d = dpa[contrast].sort_values("score_down", ascending=False)
        top = list(d.index[:top_n])
        rows = top + ([] if "HGK" in top else ["HGK"])
        y = np.arange(len(rows)) + np.array([0] * len(top) + [0.6] * (len(rows) - len(top)))
        ax.barh(y, d.loc[rows, "score_down"].clip(lower=0).values,
                color=np.where(d.loc[rows, "fdr_down"].values < fdr_cut,
                               style.DOWN, style.NOT_SIGNIFICANT),
                edgecolor="k", lw=0.5, height=0.72, zorder=2)
        ax.scatter(d.loc[rows, "score_up"].clip(lower=0).values, y, s=26, c=style.UP,
                   edgecolors="k", linewidths=0.5, zorder=3)
        labels = [style.kinase_name(k) + (f"  (rank {int(d.loc[k, 'rank_down'])})"
                                          if k not in top else "") for k in rows]
        ax.set_yticks(y)
        ax.set_yticklabels(labels, fontsize=8.5)
        for tl, k in zip(ax.get_yticklabels(), rows):
            if k in MAP4K4_MATRICES:
                tl.set_fontweight("bold")
        ax.invert_yaxis()
        ax.set(xlabel="enrichment score", title=style.COMPARISON_LABEL[contrast])
        sns.despine(ax=ax)


def _panel_c(ax, fractions: pd.DataFrame) -> None:
    """% of sites carrying a MAP4K4 motif, decreased vs unchanged vs increased."""
    groups = [("down", style.DOWN, "decreased"),
              ("unreg", style.NOT_SIGNIFICANT, "unchanged"),
              ("up", style.UP, "increased")]
    w = 0.26
    for gi, (g, colour, label) in enumerate(groups):
        for ci, contrast in enumerate(ORDER):
            r = fractions[(fractions.contrast == contrast) & (fractions.group == g)].iloc[0]
            x0 = ci + (gi - 1) * w
            ax.bar(x0, r.pct, w * 0.92, color=colour, edgecolor="k", lw=0.5,
                   label=label if ci == 0 else None)
            ax.errorbar(x0, r.pct, yerr=[[r.pct - r.ci_lo], [r.ci_hi - r.pct]], c="k",
                        lw=0.8, capsize=2)
    for ci, contrast in enumerate(ORDER):
        r = fractions[(fractions.contrast == contrast) & (fractions.group == "down")].iloc[0]
        top = fractions[fractions.contrast == contrast].ci_hi.max()
        ax.text(ci, top + 0.5, f"OR {r.OR:.1f}\nP = {r.P_fisher:.1g}".replace("e-", "e−"),
                ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([style.COMPARISON_LABEL[c] for c in ORDER], fontsize=9)
    ax.set_ylim(0, fractions.ci_hi.max() * 1.45)
    ax.set(ylabel="% sites with MAP4K4 motif",
           title="MAP4K4-motif sites (decreased vs unchanged)")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    sns.despine(ax=ax)


def _panel_d(ax, dpa: dict, fdr_cut: float) -> None:
    paks = [k for k in PAKS if k in dpa["KO"].index]
    w = 0.26
    for ci, contrast in enumerate(ORDER):
        fdr = dpa[contrast].reindex(paks).fdr_up.clip(lower=1e-300)
        ax.bar(np.arange(len(paks)) + (ci - 1) * w, -np.log10(fdr), w * 0.92,
               color=style.COMPARISON_COLOR[contrast], edgecolor="k", lw=0.5,
               label=style.COMPARISON_LABEL[contrast])
    ax.axhline(-np.log10(fdr_cut), c="k", ls="--", lw=0.7)
    ax.text(len(paks) - 0.5, -np.log10(fdr_cut) + 0.1, f"FDR {fdr_cut}", ha="right",
            va="bottom", fontsize=8, color="#555555")
    ax.set_xticks(range(len(paks)))
    ax.set_xticklabels(paks, fontsize=9)
    ax.set(ylabel="−log10 FDR (increased sites)", title="PAK-family motifs among increased sites")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.3)  # headroom for the legend
    ax.legend(frameon=False, fontsize=8, loc="upper right", ncol=3)
    sns.despine(ax=ax)


def figure(
    map4k4_sites: pd.DataFrame,
    sample_groups: pd.Series,
    dpa: dict,
    fractions: pd.DataFrame,
    fv,
    out_dir,
    control: str = "WT",
    treatment: str = "KO",
    imputed_below: float = 11.5,
    top_n: int = 10,
    top_n_kinases: int = 15,
    fdr_cut: float = 0.1,
    figsize: tuple[float, float] = (11, 10.5),
) -> None:
    """A (top), B kinase ranking (middle), C motif sites | D PAK motifs (bottom)."""
    fig = plt.figure(figsize=figsize)
    gs = fig.add_gridspec(3, 2, height_ratios=[0.8, 1.15, 1], hspace=0.75, wspace=0.3,
                          left=0.09, right=0.98, top=0.95, bottom=0.06)
    ax_a = fig.add_subplot(gs[0, :])
    _panel_a(ax_a, map4k4_sites, sample_groups, control, treatment, imputed_below)
    _letter(ax_a, "A", dx=-0.045)

    sub = GridSpecFromSubplotSpec(1, 3, subplot_spec=gs[1, :], wspace=0.75)
    axes_b = [fig.add_subplot(sub[0, j]) for j in range(3)]
    _panel_b(axes_b, dpa, top_n, fdr_cut)
    _letter(axes_b[0], "B", dx=-0.35)
    axes_b[1].legend(
        handles=[
            Patch(fc=style.DOWN, ec="k", label=f"decreased sites, FDR < {fdr_cut}"),
            Patch(fc=style.NOT_SIGNIFICANT, ec="k", label=f"decreased sites, FDR ≥ {fdr_cut}"),
            plt.Line2D([], [], marker="o", ls="", mfc=style.UP, mec="k",
                       label="increased sites, same kinase"),
        ],
        frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=3,
    )

    ax_c = fig.add_subplot(gs[2, 0])
    _panel_c(ax_c, fractions)
    _letter(ax_c, "C")
    ax_d = fig.add_subplot(gs[2, 1])
    _panel_d(ax_d, dpa, fdr_cut)
    _letter(ax_d, "D")

    fv.captions["supp_phospho_kinase_motifs"] = (
        "Validation of the MAP4K4 KO and kinase motif analysis. (A) log2 intensities of all "
        "quantified MAP4K4 phosphosites in WT and MAP4K4 KO cells (n = 4; line, mean). Dashed "
        "line, intensity below which values were imputed; all MAP4K4 sites fall to this background "
        "level in every KO sample. (B) Kinase motifs enriched among decreased phosphosites, per "
        f"comparison: the {top_n} kinases with the highest enrichment score (log2 frequency factor "
        "× −log10 P; one-sided Fisher's exact test of sites assigned to the kinase among decreased "
        f"versus unchanged sites). Blue, FDR < {fdr_cut} (Benjamini–Hochberg across 311 kinases); "
        f"grey, FDR ≥ {fdr_cut}. Red dots, score of the same kinase among increased sites (0 = not "
        f"enriched). MAP4K4 is shown with its rank when it is not among the top {top_n}. "
        "(C) Percentage of phosphosites carrying a MAP4K4 motif (MAP4K4 among the site's "
        f"{top_n_kinases} best-matching of 311 kinases) among decreased, unchanged and increased "
        "sites (Wilson 95% CI). Odds ratio (OR) and two-sided Fisher's exact P for decreased "
        "versus unchanged sites. (D) Enrichment of PAK-family motifs among increased sites "
        f"(−log10 FDR); dashed line, FDR = {fdr_cut}. Decreased/increased, P < 0.05 and "
        "|log2FC| ≥ 0.58 after protein correction. The KO (vs WT) and inhibitor (vs DMSO) "
        "experiments are independent and were analysed separately."
    )
    fv.save(out_dir / "supp_phospho_kinase_motifs.pdf", fig=fig)
