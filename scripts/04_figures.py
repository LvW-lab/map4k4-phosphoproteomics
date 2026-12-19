"""Step 4: the manuscript figures.

Every figure is written twice (see ``figversions.py``): a descriptive version with
titles and a caption, and a clean version for assembling the manuscript figure.

* ``reactome_dotplot_down`` / ``_up``                 pathway enrichment
* ``kinase_updown_scatter``                           kinase motif enrichment
* ``candidate_MAP4K4_substrates_heatmap_overview``    candidate substrates
* ``supp_phospho_kinase_motifs``                      supplementary figure
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from map4k4_phospho import io, kinase_library  # noqa: E402
from map4k4_phospho.config import add_config_argument, load_config  # noqa: E402
from map4k4_phospho.figures.style import apply_theme  # noqa: E402
from map4k4_phospho.figures import candidates as candidate_fig  # noqa: E402
from map4k4_phospho.figures import kinases as kinase_fig  # noqa: E402
from map4k4_phospho.figures import pathways as pathway_fig  # noqa: E402
from map4k4_phospho.figures import supplementary as supp_fig  # noqa: E402
from map4k4_phospho.figversions import FigVersions  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__))
    cfg = load_config(parser.parse_args(argv).config)
    apply_theme()

    ecfg, kcfg = cfg.enrichment, cfg.kinase_library
    contrasts = io.contrasts(cfg)
    all_contrasts = [c for cs in contrasts.values() for c in cs]
    out = cfg.figures_dir
    fv = FigVersions(out, title="MAP4K4 phosphoproteomics")

    enrichment = io.load_table(cfg, "enrichment", index_col=None)
    for direction in ("down", "up"):
        pathway_fig.dot_plot(enrichment, direction, fv, out, top_n=ecfg["top_n"], cap=ecfg["fdr_cap"])

    dpa = {c: io.load_table(cfg, f"motif_enrichment_{c}") for c in all_contrasts}
    kinase_fig.up_down_scatter(
        dpa, kinase_library.load_kinome(cfg.reference_dir, kcfg["version"]), fv, out,
        fdr_cut=kcfg["fdr"],
    )

    candidate_fig.heatmap(
        io.load_table(cfg, "candidates_ko"),
        io.load_table(cfg, "candidates_inhibitor"),
        contrasts["inhibitor"],
        fv, out, top_n_kinases=kcfg["top_n_kinases"],
    )

    supp_fig.figure(
        io.load_table(cfg, "map4k4_sites_ko"),
        io.load_table(cfg, "samples_ko")["group"],
        dpa,
        io.load_table(cfg, "motif_fractions", index_col=None),
        fv, out,
        control=cfg.ko["control"],
        treatment=cfg.ko["treatment"],
        imputed_below=cfg.ko["imputed_below"],
        top_n_kinases=kcfg["top_n_kinases"],
        fdr_cut=kcfg["fdr"],
    )

    print(f"figures written to {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
