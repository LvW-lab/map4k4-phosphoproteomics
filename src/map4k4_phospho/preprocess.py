"""Reading the raw tables, filtering, imputation and correction for protein abundance.

Both experiments end in the same shape:

``PreparedExperiment`` with protein-corrected log2 phosphosite values, the matching
protein values, a mask of imputed values and a site -> gene mapping.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd


@dataclass
class PreparedExperiment:
    """Everything the differential test needs for one experiment."""

    name: str
    sites: pd.DataFrame  # protein-corrected log2 values, index = site id
    sites_uncorrected: pd.DataFrame
    sites_raw: pd.DataFrame  # all sites before protein correction (incl. those without a protein)
    proteins: pd.DataFrame  # log2 values, index = gene
    imputed: pd.DataFrame  # boolean mask, same shape as sites_uncorrected
    site_gene: pd.Series  # site id -> gene
    groups: pd.Series  # sample -> group
    control: str
    contrasts: list[str]


# --------------------------------------------------------------------- helpers
def first_gene(s: pd.Series) -> pd.Series:
    """'AAA;BBB' -> 'AAA' (protein groups report several gene names)."""
    return s.astype(str).str.split(";").str[0].str.strip()


def filter_valid(df: pd.DataFrame, groups: pd.Series, min_valid: int) -> pd.DataFrame:
    """Keep rows with at least ``min_valid`` observed values in at least one group."""
    n_valid = df.notna().T.groupby(groups.reindex(df.columns).values).sum().T
    return df[(n_valid >= min_valid).any(axis=1)]


def impute_downshift(
    df: pd.DataFrame, shift: float = 1.8, width: float = 0.3, seed: int = 42
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Per-sample imputation from a down-shifted normal (Perseus-style).

    Returns the imputed frame and the mask of values that were missing.
    """
    rng = np.random.default_rng(seed)
    out, mask = df.copy(), df.isna()
    for c in df.columns:
        x = df[c].dropna()
        mu, sd = x.mean() - shift * x.std(), x.std() * width
        out.loc[mask[c], c] = rng.normal(mu, sd, int(mask[c].sum()))
    return out, mask


def median_normalise(df: pd.DataFrame) -> pd.DataFrame:
    """Shift every sample to a common median."""
    return df - df.median() + df.median().median()


def correct_for_protein(
    sites: pd.DataFrame,
    proteins: pd.DataFrame,
    site_gene: pd.Series,
    usable_genes: set[str] | None = None,
) -> pd.DataFrame:
    """``corrected site = log2 site - log2 protein``, per sample.

    Sites whose protein is not quantified (or not in ``usable_genes``) are dropped,
    so the result tracks phosphorylation occupancy rather than protein abundance.
    """
    genes = set(proteins.index) if usable_genes is None else set(usable_genes) & set(proteins.index)
    keep = [s for s in sites.index if site_gene[s] in genes]
    return sites.loc[keep] - proteins.loc[site_gene[keep].values].values


# ------------------------------------------------------------- experiment one
def load_inhibitor(
    phospho_path: Path, proteome_path: Path, cfg: dict
) -> PreparedExperiment:
    """Inhibitor time course: un-imputed text exports, imputed here."""
    control, contrasts = cfg["control"], list(cfg["contrasts"])
    group_order = [control] + contrasts

    raw = pd.read_csv(phospho_path, sep="\t")
    samples = [c for c in raw.columns if c.split("_")[0] in group_order]
    groups = pd.Series({c: c.split("_")[0] for c in samples})

    ph = raw.dropna(subset=["Gene"]).copy()
    ph["Gene"] = first_gene(ph["Gene"])
    ph["site_id"] = ph["psite"].astype(str)
    dup = ph["site_id"].duplicated(keep=False)
    if dup.any():  # one site reported by several peptides -> unique ids
        ph.loc[dup, "site_id"] = (
            ph.loc[dup, "site_id"] + "_" + ph[dup].groupby("site_id").cumcount().add(1).astype(str)
        )
    ph = ph.set_index("site_id")
    site_gene = ph["Gene"]

    ph_x = ph[samples].apply(pd.to_numeric, errors="coerce")
    ph_f = filter_valid(ph_x, groups, cfg["min_valid"])
    ph_imp, ph_mask = impute_downshift(ph_f, **cfg["impute"])

    pr = pd.read_csv(proteome_path, sep="\t").dropna(subset=["Gene"])
    pr["Gene"] = first_gene(pr["Gene"])
    pr_x = pr.set_index("Gene")[samples].apply(pd.to_numeric, errors="coerce")
    # duplicated gene names: keep the protein group with most values / highest intensity
    order = pd.DataFrame({"n": pr_x.notna().sum(1), "med": pr_x.median(1)})
    pr_x = pr_x.loc[order.sort_values(["n", "med"], ascending=False).index]
    pr_x = pr_x[~pr_x.index.duplicated(keep="first")]
    pr_f = filter_valid(pr_x, groups, cfg["min_valid"])
    pr_imp, pr_mask = impute_downshift(pr_f, **cfg["impute"])

    # correcting with imputed protein values would only add noise
    well_measured = set(pr_imp.index[(~pr_mask).mean(1) >= cfg["protein_min_obs_frac"]])
    corrected = correct_for_protein(ph_imp, pr_imp, site_gene, well_measured)

    print(
        f"inhibitor: {len(ph_x)} sites -> {len(ph_f)} after the valid-value filter "
        f"({site_gene[ph_f.index].nunique()} proteins); {ph_mask.values.mean():.1%} of values imputed; "
        f"{len(corrected)} sites keep a well-quantified protein"
    )
    return PreparedExperiment(
        name="inhibitor",
        sites=corrected,
        sites_uncorrected=ph_imp.loc[corrected.index],
        sites_raw=ph_imp,
        proteins=pr_imp,
        imputed=ph_mask,
        site_gene=site_gene,
        groups=groups,
        control=control,
        contrasts=contrasts,
    )


# ------------------------------------------------------------- experiment two
def load_ko(phospho_path: Path, proteome_path: Path, cfg: dict) -> PreparedExperiment:
    """KO clone vs WT: Excel exports that the provider already imputed."""
    prefix = cfg["abundance_prefix"]
    control, treatment = cfg["control"], cfg["treatment"]

    ph_raw = pd.read_excel(phospho_path, header=1)
    pr_raw = pd.read_excel(proteome_path, header=1)
    abundance_cols = [c for c in ph_raw.columns if str(c).startswith(prefix)]
    samples = [c.replace(prefix, "") for c in abundance_cols]
    groups = pd.Series({s: s.split("_")[0] for s in samples})

    pr = pr_raw.dropna(subset=["Gene_name"]).copy()
    pr["Gene"] = first_gene(pr["Gene_name"])
    pr_x = pr.set_index("Gene")[[c for c in pr_raw.columns if str(c).startswith(prefix)]].astype(float)
    pr_x.columns = samples
    pr_x = pr_x.loc[pr_x.median(1).sort_values(ascending=False).index]
    pr_x = pr_x[~pr_x.index.duplicated(keep="first")]

    ph = ph_raw.dropna(subset=["Gene_site"]).copy()
    parts = ph["Gene_site"].astype(str).str.extract(r"^(?P<Gene>.*)_(?P<res>[STY])(?P<pos>\d+)$")
    ph = ph.join(parts)
    ph = ph[ph.Gene.fillna("") != ""].copy()
    ph["Gene"] = ph["Gene"].str.split("/").str[0]  # 'CNK3/IPCEF1' -> 'CNK3'
    ph["site_id"] = ph["Gene"] + "-" + ph["res"] + ph["pos"]
    ph = ph.set_index("site_id")
    site_gene = ph["Gene"]
    ph_x = ph[abundance_cols].astype(float)
    ph_x.columns = samples

    imputed = ph_x < cfg["imputed_below"]
    if cfg.get("median_normalise", True):
        ph_x, pr_x = median_normalise(ph_x), median_normalise(pr_x)

    corrected = correct_for_protein(ph_x, pr_x, site_gene)
    print(
        f"KO clone: {len(ph_x)} sites ({site_gene.nunique()} proteins); "
        f"{imputed.values.mean():.1%} of values below the imputation cut-off; "
        f"{len(corrected)} sites keep a quantified protein"
    )
    return PreparedExperiment(
        name="ko",
        sites=corrected,
        sites_uncorrected=ph_x.loc[corrected.index],
        sites_raw=ph_x,
        proteins=pr_x,
        imputed=imputed,
        site_gene=site_gene,
        groups=groups,
        control=control,
        contrasts=[treatment],
    )
