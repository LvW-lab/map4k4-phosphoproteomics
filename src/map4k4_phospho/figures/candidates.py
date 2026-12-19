"""Candidate substrate heatmap (manuscript Figure 5D).

Two stacked blocks of the same shape: candidates selected in the KO clone (top)
and candidates selected in the inhibitor time course (bottom). Column groups are

1. phosphosite log2FC in the selecting experiment,
2. protein log2FC of the same contrast,
3. phosphosite log2FC in the *other* experiment (independent, direction only),
4. MAP4K4 (HGK) rank among the 311 Ser/Thr kinase matrices.

Every group spans one unit of width, so a group with two time points gets two
half-width cells and the two blocks stay aligned.
"""

from __future__ import annotations

import matplotlib.colors as mcolors
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Patch

UNIT_W = 0.30  # width of one column group (inches)
ROW_H = 0.15  # row height (inches)
LFC_CAP = 3  # phosphosite/other log2FC colour scale, ±LFC_CAP
PROT_CAP = 1  # protein log2FC colour scale, ±PROT_CAP

SHORT_LABEL = {"5min": "5 min", "1h": "1 h", "KO": "KO clone"}
TIER_COLOR = {"A": "#c0392b", "B/C": "#4d4d4d"}
NOT_SIGNIFICANT = "#d4d4d4"
NOT_DETECTED = "white"


def _scales(top_n_kinases: int) -> tuple[dict, dict]:
    diverging = plt.get_cmap("RdBu_r")
    cmap = {
        "site": diverging,  # diverging: non-significant changes can go either way
        "prot": plt.get_cmap("PuOr_r"),  # distinct from the phosphosite blues/reds
        "other": diverging,  # negative half identical to the site column
        "motif": plt.get_cmap("Purples_r"),  # rank 1 dark -> light
    }
    norm = {
        "site": mcolors.Normalize(-LFC_CAP, LFC_CAP),
        "prot": mcolors.Normalize(-PROT_CAP, PROT_CAP),
        "other": mcolors.Normalize(-LFC_CAP, LFC_CAP),
        "motif": mcolors.Normalize(1, top_n_kinases + 3),
    }
    return cmap, norm


def block(cand: pd.DataFrame, primary: list[str], other: list[str], top_n: int) -> dict:
    """Rows and column groups of one block.

    ``primary`` / ``other``  contrast keys of the selecting and the other experiment
    ``top_n``                maximum sites shown per tier
    """

    def subs(contrasts, column):
        return [
            (
                SHORT_LABEL[c] if len(contrasts) > 1 else "",
                cand[column.format(c=c)],
                cand[column.format(c=c)].notna(),
            )
            for c in contrasts
        ]

    other_label = "inhibitor" if other[0] != "KO" else "KO clone"
    groups = [
        ("p-site", "site", subs(primary, "logFC_{c}")),
        ("protein", "prot", subs(primary, "protein_logFC_{c}")),
        (other_label, "other", subs(other, "logFC_{c}")),
        ("MAP4K4 rank", "motif", [("", cand["HGK_rank"].astype(float), cand["HGK_rank"].notna())]),
    ]

    rows, n_total, y, ys, bounds = [], {}, 0, {}, []
    for tier in ["A", "B/C"]:
        idx = list(cand.logFC[cand.tier == tier].sort_values().index)  # lowest log2FC first
        n_total[tier] = len(idx)
        if not idx:
            continue
        if rows:
            bounds.append(y - 0.5)
        rows.append((tier, idx[:top_n]))
        for site in idx[:top_n]:
            ys[site] = y
            y += 1
    return {"c": cand, "groups": groups, "rows": rows, "n_total": n_total,
            "y": ys, "n": y, "bounds": bounds}


def _draw_block(ax, b: dict, cmap: dict, norm: dict, group_labels: bool = True) -> None:
    """``group_labels=False`` (lower block): only time-point labels and the
    other-experiment label, so the labels of the block above are not repeated."""
    c, ys = b["c"], b["y"]
    sites = list(ys)
    for g, (glab, scale, subs) in enumerate(b["groups"]):
        w = 1 / len(subs)
        for k, (slab, values, detected) in enumerate(subs):
            x0 = g + k * w
            for site in sites:
                y = ys[site]
                v = values.get(site, np.nan)
                hatch = None
                if pd.notna(v):
                    fc = cmap[scale](norm[scale](np.clip(v, norm[scale].vmin, norm[scale].vmax)))
                elif bool(detected.get(site, False)):
                    fc = NOT_SIGNIFICANT
                else:
                    fc, hatch = NOT_DETECTED, "////"
                ax.add_patch(plt.Rectangle((x0, y - 0.5), w, 1, fc=fc, ec="white", lw=0.8))
                if hatch:
                    ax.add_patch(plt.Rectangle((x0, y - 0.5), w, 1, fc="none",
                                               ec="#b0b0b0", lw=0, hatch=hatch))
                if scale == "motif" and pd.notna(v):
                    ax.text(x0 + w / 2, y, f"{int(v)}", ha="center", va="center", fontsize=8,
                            color="white" if norm[scale](v) < 0.45 else "black")
            if slab:
                ax.text(x0 + w / 2, -0.7, slab, ha="center", va="bottom", rotation=90,
                        fontsize=8, color="#444444", clip_on=False)
        has_sub = any(s[0] for s in subs)
        if group_labels or scale == "other":
            lab = glab if group_labels else "KO"
            ax.text(g + 0.5, -0.7 - (1.9 if has_sub else 0), lab, ha="center", va="bottom",
                    rotation=90, fontsize=9, fontweight="bold", clip_on=False)
        if g:
            ax.axvline(g, c="k", lw=1.2, zorder=5)
    for y in b["bounds"]:  # tier A | tier B/C
        ax.axhline(y, c="k", lw=1.2, zorder=5)
    ax.set_xlim(0, len(b["groups"]))
    ax.set_ylim(b["n"] - 0.5, -0.5)
    ax.set_xticks([])
    ax.set_yticks([ys[s] for s in sites])
    ax.set_yticklabels([f"{s}{'  P+1' if c.loc[s, 'P+1'] else ''}" for s in sites], fontsize=9)
    for label, site in zip(ax.get_yticklabels(), sites):
        label.set_color(TIER_COLOR[c.loc[site, "tier"]])
    ax.tick_params(axis="y", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)


def heatmap(
    cand_ko: pd.DataFrame,
    cand_inh: pd.DataFrame,
    inhibitor_contrasts: list[str],
    fv,
    out_dir,
    top_n: int = 10,
    top_n_kinases: int = 15,
    unit_w: float = UNIT_W,
    row_h: float = ROW_H,
) -> None:
    cmap, norm = _scales(top_n_kinases)
    blocks = [
        block(cand_ko, ["KO"], inhibitor_contrasts, top_n),
        block(cand_inh, inhibitor_contrasts, ["KO"], top_n),
    ]
    n_groups = len(blocks[0]["groups"])
    left, right, title_h, cbar_h = 1.75, 0.25, 0.08, 1.35  # inches
    head = [1.45, 0.45]  # header above each block
    width = max(left + n_groups * unit_w + right, 3.5)
    height = sum(title_h + h + b["n"] * row_h for h, b in zip(head, blocks)) + cbar_h

    fig = plt.figure(figsize=(width, height))
    y_top = height
    for i, b in enumerate(blocks):
        y_top -= title_h + head[i]
        h = b["n"] * row_h
        ax = fig.add_axes([left / width, (y_top - h) / height, n_groups * unit_w / width, h / height])
        _draw_block(ax, b, cmap, norm, group_labels=(i == 0))
        y_top -= h

    specs = [("site", "p-site log2FC", "both"), ("prot", "protein log2FC", "both"),
             ("motif", "MAP4K4 rank", "neither")]
    cw, cg = 0.9, 0.28
    x0 = (width - len(specs) * cw - (len(specs) - 1) * cg) / 2
    for k, (scale, label, extend) in enumerate(specs):
        cax = fig.add_axes([(x0 + k * (cw + cg)) / width, 0.72 / height, cw / width, 0.1 / height])
        cb = fig.colorbar(plt.cm.ScalarMappable(norm=norm[scale], cmap=cmap[scale]), cax=cax,
                          orientation="horizontal", extend=extend)
        if scale == "motif":
            cax.set_xlim(1, top_n_kinases)
            cb.set_ticks([1, 5, 10, 15])
        elif scale == "site":
            cb.set_ticks([-LFC_CAP, 0, LFC_CAP])
        cax.set_title(label, fontsize=8.5, pad=5)
        cax.tick_params(labelsize=7.5)
    fig.legend(handles=[Patch(fc=NOT_DETECTED, ec="#999999", lw=0.5, hatch="////",
                              label="not detected")],
               loc="lower center", bbox_to_anchor=(0.5, 0.03 / height), ncol=1,
               frameon=False, fontsize=8, handlelength=1.4)

    n_bc = [int((c.tier != "A").sum()) for c in (cand_ko, cand_inh)]
    fv.captions["candidate_MAP4K4_substrates_heatmap_overview"] = (
        "Candidate direct MAP4K4 substrates: phosphosites that go down (P < 0.05, |log2FC| >= 0.58 "
        "after protein correction) and carry a MAP4K4 motif (MAP4K4 among the site's "
        f"{top_n_kinases} best-matching of 311 kinases). (a) Selected in the KO clone, (b) selected "
        "in the inhibitor time course. Column groups: phosphosite log2FC in the selecting "
        "experiment; protein log2FC of the same contrast; phosphosite log2FC in the other "
        "experiment (KO clone and inhibitor time course are separate experiments, direction only); "
        "MAP4K4 (HGK) rank among 311 kinases for the site sequence (darker = better motif fit; rank "
        "printed). Inhibitor groups are split into 5 min (left) and 1 h (right). Colours show every "
        f"measured log2FC, significant or not (phosphosite scale capped at ±{LFC_CAP}, protein at "
        f"±{PROT_CAP}); grey = measured but not significant, hatched = not detected. Site labels: "
        "red = tier A (also down in the other experiment), black = tier B/C (the line separates the "
        f"tiers); tier B/C shows the top {top_n} of {n_bc[0]} (a) and all {n_bc[1]} (b) sites. "
        "P+1 = proline at +1 (disfavoured by MAP4K4)."
    )
    fv.save(out_dir / "candidate_MAP4K4_substrates_heatmap_overview.pdf", fig=fig)
