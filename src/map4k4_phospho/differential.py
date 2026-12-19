"""Differential phosphorylation with a limma-style moderated t-test.

Python re-implementation of ``limma::eBayes`` (Smyth, 2004): the site-wise residual
variances of a one-way design are squeezed towards a common prior fitted by the
method of moments on a scaled inverse chi-square distribution.
"""

from __future__ import annotations

import re

import numpy as np
import pandas as pd
from scipy import special, stats
from statsmodels.stats.multitest import multipletests

from .preprocess import PreparedExperiment


def _trigamma_inv(x: float) -> float:
    """Invert the trigamma function by Newton iteration (as limma does)."""
    y = 0.5 + 1.0 / x
    for _ in range(50):
        tri = special.polygamma(1, y)
        step = tri * (1 - tri / x) / special.polygamma(2, y)
        y += step
        if -step / y < 1e-8:
            break
    return y


def fit_f_distribution(s2: np.ndarray, df: int) -> tuple[float, float]:
    """Prior degrees of freedom d0 and prior variance s0^2 for the given variances."""
    s2 = s2[np.isfinite(s2) & (s2 > 0)]
    e = np.log(s2) - special.digamma(df / 2) + np.log(df / 2)
    e_mean, e_var = e.mean(), e.var(ddof=1) - special.polygamma(1, df / 2)
    if e_var <= 0:
        return np.inf, float(np.exp(e_mean))
    d0 = 2 * _trigamma_inv(e_var)
    return d0, float(np.exp(e_mean + special.digamma(d0 / 2) - np.log(d0 / 2)))


def moderated_t(
    values: pd.DataFrame, groups: pd.Series, control: str, contrasts: list[str], verbose: bool = True
) -> dict[str, pd.DataFrame]:
    """One moderated t-test per contrast against ``control``.

    The residual variance comes from the full one-way design over all groups, so
    every contrast of an experiment shares the same variance estimate.
    """
    g = groups.reindex(values.columns).values
    X = values.values
    levels = list(dict.fromkeys(g))
    mean = {lv: X[:, g == lv].mean(1) for lv in levels}
    n = {lv: int((g == lv).sum()) for lv in levels}

    ss = sum(((X[:, g == lv] - mean[lv][:, None]) ** 2).sum(1) for lv in levels)
    df = len(g) - len(levels)
    s2 = ss / df
    d0, s0sq = fit_f_distribution(s2, df)
    s2_post = np.full_like(s2, s0sq) if np.isinf(d0) else (d0 * s0sq + df * s2) / (d0 + df)
    df_total = min(df + d0, df * len(s2))
    if verbose:
        print(f"  prior df d0 = {d0:.2f}, s0^2 = {s0sq:.3f}, residual df = {df}")

    out = {}
    for t in contrasts:
        lfc = mean[t] - mean[control]
        tt = lfc / np.sqrt(s2_post * (1 / n[t] + 1 / n[control]))
        p = 2 * stats.t.sf(np.abs(tt), df_total)
        out[t] = pd.DataFrame(
            {
                "logFC": lfc,
                "AveExpr": X.mean(1),
                "t": tt,
                "P.Value": p,
                "adj.P.Val": multipletests(p, method="fdr_bh")[1],
            },
            index=values.index,
        )
    return out


def split_site(site_id: str) -> tuple[str, str, int]:
    """'MAP4K4-S771' or 'MAP4K4-S771_2' -> ('MAP4K4', 'S', 771)."""
    gene, rp = re.sub(r"_\d+$", "", str(site_id)).rsplit("-", 1)
    return gene, rp[0], int(rp[1:])


def annotate(
    results: dict[str, pd.DataFrame],
    exp: PreparedExperiment,
    thresholds: dict,
) -> dict[str, pd.DataFrame]:
    """Add gene, residue, position, imputation counts and the regulated call."""
    p_cut, lfc_cut = thresholds["p"], thresholds["lfc"]
    min_imputed = thresholds["onoff_min_imputed"]
    ctrl_cols = [c for c in exp.imputed.columns if exp.groups[c] == exp.control]

    for t, r in results.items():
        r.insert(0, "Gene", exp.site_gene.reindex(r.index).values)
        parts = [split_site(s) for s in r.index]
        r["res"] = [p[1] for p in parts]
        r["pos"] = [p[2] for p in parts]
        trt_cols = [c for c in exp.imputed.columns if exp.groups[c] == t]
        mask = exp.imputed.reindex(r.index)
        r["n_imputed_ctrl"] = mask[ctrl_cols].sum(1).values
        r["n_imputed_trt"] = mask[trt_cols].sum(1).values
        # a site resting on imputed values: direction reliable, size is not
        r["onoff"] = (r.n_imputed_ctrl >= min_imputed) | (r.n_imputed_trt >= min_imputed)
        r["reg"] = np.where(
            (r["P.Value"] < p_cut) & (r.logFC >= lfc_cut),
            "up",
            np.where((r["P.Value"] < p_cut) & (r.logFC <= -lfc_cut), "down", "unreg"),
        )
    return results


def run(exp: PreparedExperiment, thresholds: dict) -> dict[str, pd.DataFrame]:
    """Differential phosphorylation for one prepared experiment."""
    print(f"{exp.name}: moderated t-test on protein-corrected sites")
    res = moderated_t(exp.sites, exp.groups, exp.control, exp.contrasts)
    res = annotate(res, exp, thresholds)
    for t, r in res.items():
        print(
            f"  {t}: {int((r.reg == 'up').sum())} up, {int((r.reg == 'down').sum())} down "
            f"of {len(r)} sites (P < {thresholds['p']}, |log2FC| >= {thresholds['lfc']})"
        )
    return res


def run_proteome(exp: PreparedExperiment, thresholds: dict) -> dict[str, pd.DataFrame]:
    """The same test on protein level, used to show that site changes are not protein changes."""
    print(f"{exp.name}: moderated t-test on the proteome")
    res = moderated_t(exp.proteins, exp.groups, exp.control, exp.contrasts)
    for t, r in res.items():
        r.insert(0, "Gene", r.index)
    return res
