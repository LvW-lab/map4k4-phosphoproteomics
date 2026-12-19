"""Pathway over-representation analysis with Enrichr libraries (via gseapy).

Gene lists are the phosphoproteins with at least one regulated site, split by
direction. The hypergeometric test runs locally against an explicit background,
and the FDR is Benjamini-Hochberg over *all* tested terms of a library, including
the terms without a hit, so it does not depend on how many terms happen to overlap.
"""

from __future__ import annotations

from pathlib import Path

import gseapy as gp
import numpy as np
import pandas as pd
from statsmodels.stats.multitest import multipletests


def load_library(name: str, cache_dir: Path) -> dict[str, list[str]]:
    """Download an Enrichr library once and cache it as a GMT file."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    f = cache_dir / f"{name}.gmt"
    if not f.exists():
        print(f"  downloading Enrichr library {name}")
        lib = gp.get_library(name=name, organism="Human")
        with open(f, "w", encoding="utf-8") as fh:
            for term, genes in lib.items():
                fh.write("\t".join([term, ""] + list(genes)) + "\n")
    return gp.read_gmt(str(f))


def genome_background(library_names: list[str], cache_dir: Path) -> list[str]:
    """Union of all genes in the given libraries (approximates Enrichr's default)."""
    genes: set[str] = set()
    for name in library_names:
        for members in load_library(name, cache_dir).values():
            genes.update(members)
    return sorted(genes)


def gene_lists(results: dict[str, pd.DataFrame]) -> dict[str, set[str]]:
    """{'<contrast>_<direction>': genes with >= 1 regulated site in that direction}."""
    out = {}
    for contrast, r in results.items():
        for direction in ("up", "down"):
            out[f"{contrast}_{direction}"] = set(r.loc[r.reg == direction, "Gene"])
    return out


def enrich(
    genes: set[str],
    background: list[str],
    libraries: dict[str, dict[str, list[str]]],
    label: str,
    cfg: dict,
) -> pd.DataFrame:
    """Over-representation of every library term in one gene list."""
    bg = set(background)
    query = sorted(set(genes) & bg)
    if len(query) < cfg["min_genes"]:
        print(f"  {label}: only {len(query)} genes in the background - skipped")
        return pd.DataFrame()

    frames = []
    for key, lib in libraries.items():
        # restrict terms to the background first, so "all tested terms" is well defined
        sets = {
            t: g
            for t, g in lib.items()
            if cfg["min_term_size"] <= len(set(g) & bg) <= cfg["max_term_size"]
        }
        res = gp.enrichr(
            gene_list=query, gene_sets=sets, background=bg, outdir=None, no_plot=True, verbose=False
        ).results.copy()
        if res.empty:
            continue
        res["Gene_set"] = key
        res["n_tested_terms"] = len(sets)
        res["overlap"] = res["Genes"].str.count(";") + 1
        res["term_size_bg"] = res["Term"].map(lambda t: len(set(sets[t]) & bg))
        res["Overlap"] = res["overlap"].astype(str) + "/" + res["term_size_bg"].astype(str)
        p_all = np.ones(len(sets))  # terms without a hit have P = 1
        p_all[: len(res)] = res["P-value"].values
        res["FDR_all_terms"] = multipletests(p_all, method="fdr_bh")[1][: len(res)]
        frames.append(res)

    if not frames:
        return pd.DataFrame()
    out = pd.concat(frames, ignore_index=True)
    out.insert(0, "compartment", label)
    out["n_query"] = len(query)
    keep = [
        "compartment", "Gene_set", "Term", "Overlap", "overlap", "term_size_bg", "n_query",
        "P-value", "Adjusted P-value", "FDR_all_terms", "Odds Ratio", "Combined Score",
        "n_tested_terms", "Genes",
    ]
    return out[keep].sort_values(["Gene_set", "P-value"])


def run(
    results: dict[str, pd.DataFrame], cfg: dict, cache_dir: Path
) -> pd.DataFrame:
    """Enrichment for every contrast and direction of one experiment."""
    libraries = {k: load_library(v, cache_dir) for k, v in cfg["libraries"].items()}
    background = genome_background(cfg.get("background_libraries", list(cfg["libraries"].values())), cache_dir)
    print(f"  genome-wide background: {len(background)} genes")

    frames = []
    for label, genes in gene_lists(results).items():
        e = enrich(genes, background, libraries, label, cfg)
        if not e.empty:
            frames.append(e)
    return pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
