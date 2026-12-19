"""Step 3: kinase motif scoring, motif enrichment and candidate substrates.

Scores every Ser/Thr site with the Kinase Library matrices (downloaded on first
run), tests which kinase motifs are over-represented among the regulated sites, and
selects the candidate direct MAP4K4 substrates of each experiment.

Writes, to ``results/tables``: ``kinase_percentiles_<experiment>``,
``motif_enrichment_<contrast>``, ``motif_fractions``, ``candidates_ko`` and
``candidates_inhibitor``.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from map4k4_phospho import candidates, io, kinase_library  # noqa: E402
from map4k4_phospho.config import add_config_argument, load_config  # noqa: E402


def _protein_logfc(cfg, experiment: str, contrast: str) -> pd.Series:
    """Protein-level log2FC of one contrast, indexed by gene (duplicates dropped)."""
    t = io.load_table(cfg, f"proteome_{experiment}_{contrast}")
    return t.logFC[~t.index.duplicated()]


def main(argv: list[str] | None = None) -> int:
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__))
    cfg = load_config(parser.parse_args(argv).config)
    kcfg = cfg.kinase_library
    top_n, fdr_cut = kcfg["top_n_kinases"], kcfg["fdr"]

    lib = kinase_library.load(cfg.reference_dir, kcfg["version"])
    proteome = kinase_library.read_fasta_gz(kinase_library.fetch_uniprot(cfg.reference_dir))

    stats = io.load_differential(cfg)
    kl, fractions = {}, []
    for experiment, cs in io.contrasts(cfg).items():
        print(f"{experiment}: scoring sites against {len(lib.kinases)} kinase matrices")
        kl[experiment] = kinase_library.score_experiment(stats[cs[0]], lib, proteome)
        io.save_table(
            pd.concat([kl[experiment]["window"].rename("window"), kl[experiment]["pct"].round(1)], axis=1),
            cfg, f"kinase_percentiles_{experiment}",
        )
        for contrast in cs:
            dpa = kinase_library.motif_enrichment(
                stats[contrast], kl[experiment]["rank"], top_n, fdr_cut
            )
            io.save_table(dpa, cfg, f"motif_enrichment_{contrast}")
            best = dpa.sort_values("score_down", ascending=False).head(3).index
            print(f"  {contrast}: decreased-site motifs by enrichment score: {', '.join(best)}")

            f = candidates.motif_fraction(stats[contrast], kl[experiment]["rank"], top_n)
            f.insert(0, "contrast", contrast)
            fractions.append(f)
    io.save_table(pd.concat(fractions, ignore_index=True), cfg, "motif_fractions", )

    inhibitor_contrasts = io.contrasts(cfg)["inhibitor"]
    ko_contrast = io.contrasts(cfg)["ko"][0]
    blocks = {
        "ko": dict(
            primary={ko_contrast: stats[ko_contrast]},
            kl=kl["ko"],
            other={c: stats[c] for c in inhibitor_contrasts},
            protein_logfc={ko_contrast: _protein_logfc(cfg, "ko", ko_contrast)},
        ),
        "inhibitor": dict(
            primary={c: stats[c] for c in inhibitor_contrasts},
            kl=kl["inhibitor"],
            other={ko_contrast: stats[ko_contrast]},
            protein_logfc={c: _protein_logfc(cfg, "inhibitor", c) for c in inhibitor_contrasts},
        ),
    }
    for name, kwargs in blocks.items():
        print(f"{name}-prioritised candidates")
        cand = candidates.select(top_n=top_n, thresholds=cfg.thresholds, **kwargs)
        candidates.summarise(cand, name)
        io.save_table(cand, cfg, f"candidates_{name}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
