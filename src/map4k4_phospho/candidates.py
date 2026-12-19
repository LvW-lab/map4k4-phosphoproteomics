"""Candidate direct MAP4K4 substrates.

A candidate is a phosphosite that

* goes down when MAP4K4 is removed (P < 0.05 and log2FC <= -0.58, protein-corrected), and
* carries a MAP4K4 motif: MAP4K4 (matrix name ``HGK``) is among the site's N
  best-matching kinases.

Candidates are selected separately in each experiment and then looked up in the
other one. Because the experiments are independent, only the direction of change
is compared: a site that also goes down in the other experiment is "confirmed"
(tier A), everything else is tier B/C (not confirmed, or not detected there).
"""

from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import stats

MAP4K4 = "HGK"  # the Kinase Library matrix name for MAP4K4
PARALOGUES = ["HGK", "TNIK", "MINK"]


def motif_fraction(stats_table: pd.DataFrame, rank: pd.DataFrame, top_n: int) -> pd.DataFrame:
    """Fraction of MAP4K4-motif sites among down, unchanged and up sites.

    Reports the Wilson confidence interval and, for the regulated groups, the odds
    ratio against unchanged sites with a two-sided Fisher's exact test.
    """
    d = stats_table.reindex(rank.index)
    like = (rank[MAP4K4] <= top_n).reindex(d.index)

    def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
        if n == 0:
            return np.nan, np.nan
        p = k / n
        denom = 1 + z**2 / n
        centre = (p + z**2 / (2 * n)) / denom
        half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
        return 100 * (centre - half), 100 * (centre + half)

    groups = {g: (d.reg == g).values for g in ("down", "unreg", "up")}
    k_unreg, n_unreg = int(like[groups["unreg"]].sum()), int(groups["unreg"].sum())

    rows = []
    for g, mask in groups.items():
        k, n = int(like[mask].sum()), int(mask.sum())
        lo, hi = wilson(k, n)
        row = {"group": g, "motif_sites": k, "n_sites": n,
               "pct": 100 * k / n if n else np.nan, "ci_lo": lo, "ci_hi": hi}
        if g != "unreg":
            odds, p = stats.fisher_exact([[k, n - k], [k_unreg, n_unreg - k_unreg]])
            row.update(OR=odds, P_fisher=p)
        rows.append(row)
    return pd.DataFrame(rows)


def select(
    primary: dict[str, pd.DataFrame],
    kl: dict,
    other: dict[str, pd.DataFrame],
    protein_logfc: dict[str, pd.Series],
    top_n: int,
    thresholds: dict,
) -> pd.DataFrame:
    """Candidates selected in one experiment, annotated with the other experiment.

    ``primary``       differential tables of the selecting experiment, by contrast
                      (a site qualifies if it goes down in at least one of them)
    ``kl``            the motif scoring of that experiment (``window``, ``pct``, ``rank``)
    ``other``         differential tables of the other experiment, by contrast
    ``protein_logfc`` protein-level log2FC per contrast of the selecting experiment
    """
    rank, pct, window = kl["rank"], kl["pct"], kl["window"]
    sites = rank.index
    p_cut, lfc_cut = thresholds["p"], thresholds["lfc"]

    lfc = pd.DataFrame({c: r.logFC.reindex(sites) for c, r in primary.items()})
    pvals = pd.DataFrame({c: r["P.Value"].reindex(sites) for c, r in primary.items()})
    down = (pvals < p_cut) & (lfc <= -lfc_cut)
    is_down = down.any(axis=1)
    is_motif = rank[MAP4K4] <= top_n

    odds, p = stats.fisher_exact(pd.crosstab(is_down, is_motif).values, alternative="greater")
    print(
        f"  MAP4K4-motif sites: {is_motif.mean():.1%} of all S/T sites, "
        f"{is_motif[is_down].mean():.1%} of the sites going down (Fisher P = {p:.2g})"
    )

    keep = sites[is_down & is_motif]
    gene = next(iter(primary.values())).Gene.reindex(keep)
    cand = pd.DataFrame({"Gene": gene}, index=keep)
    # one representative effect size: the strongest significant decrease
    cand["logFC"] = lfc.loc[keep].where(down.loc[keep]).min(axis=1)
    cand["window"] = window.reindex(keep)
    cand["MAP4K4_pct"] = pct.loc[keep, MAP4K4].round(1)
    for k in PARALOGUES:
        cand[f"{k}_rank"] = rank.loc[keep, k].astype(int)
    cand["top3_kinases"] = [", ".join(rank.loc[s].nsmallest(3).index) for s in keep]
    # proline at +1: disfavoured by MAP4K4, typical of MAPK/CDK sites
    cand["P+1"] = cand.window.str[8].str.upper().eq("P")
    cand["onoff"] = next(iter(primary.values())).onoff.reindex(keep).fillna(False)

    for contrast, r in primary.items():
        cand[f"logFC_{contrast}"] = r.logFC.reindex(keep)
        cand[f"P_{contrast}"] = r["P.Value"].reindex(keep)
    for contrast, lfc_series in protein_logfc.items():
        cand[f"protein_logFC_{contrast}"] = lfc_series.reindex(cand.Gene).values

    confirmed = pd.Series(False, index=keep)
    for contrast, r in other.items():
        cand[f"logFC_{contrast}"] = r.logFC.reindex(keep)
        cand[f"P_{contrast}"] = r["P.Value"].reindex(keep)
        confirmed |= (cand[f"P_{contrast}"] < p_cut) & (cand[f"logFC_{contrast}"] < 0)
    cand["confirmed"] = confirmed
    cand["tier"] = np.where(confirmed, "A", "B/C")
    cand["measured_in_other"] = cand[[f"logFC_{c}" for c in other]].notna().any(axis=1)
    return cand.sort_values(["tier", "logFC"])


def summarise(cand: pd.DataFrame, label: str) -> None:
    print(
        f"  {label}: {len(cand)} candidate sites on {cand.Gene.nunique()} proteins; "
        f"tier A (confirmed in the other experiment): {int((cand.tier == 'A').sum())}; "
        f"proline at +1: {int(cand['P+1'].sum())}"
    )
