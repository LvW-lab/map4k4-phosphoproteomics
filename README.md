# MAP4K4 phosphoproteomics (U251)

Analysis pipeline for the phosphoproteomics figures of the MAP4K4 manuscript. Two
independent experiments in U251 glioblastoma cells are analysed separately and only
ever compared by direction of change:

| experiment | comparison | n |
| --- | --- | --- |
| MAP4K4 inhibitor (PF-06260933, 10 µM) | 5 min and 1 h vs DMSO | 4 per group |
| MAP4K4 KO clone | KO vs parental WT | 4 per group |

**The data are not in this repository** — only the pipeline. See
[`data/README.md`](data/README.md) for the input files the scripts expect.

## What it does

1. **Preprocessing** (`preprocess.py`) — valid-value filter, Perseus-style down-shifted
   normal imputation (inhibitor only; the KO tables arrive imputed and are median
   normalised), and protein correction: `corrected site = log2 site − log2 protein`
   per sample, so the results track phosphorylation rather than protein abundance.
2. **Differential phosphorylation** (`differential.py`) — a limma-style moderated
   t-test re-implemented in Python. A site is regulated at P < 0.05 and
   |log2FC| ≥ 0.58; sites resting on imputed values are flagged as present/absent.
3. **Pathway enrichment** (`enrichment.py`) — Reactome over-representation of the
   proteins with at least one regulated site, against a genome-wide background, with
   the FDR computed over all tested terms.
4. **Kinase motifs** (`kinase_library.py`) — every Ser/Thr site is scored against the
   311 Kinase Library matrices (Johnson et al., *Nature* 2023), converted to a
   percentile against ~83,000 reference sites, and assigned to its 15 best-matching
   kinases; a one-sided Fisher's exact test per kinase asks whether its motif is
   over-represented among the sites going down (or up).
5. **Candidate substrates** (`candidates.py`) — sites that go down and carry a MAP4K4
   motif, selected in each experiment and looked up in the other one.
6. **Figures** (`figures/`) — each figure is saved twice: a descriptive version with
   titles and a caption, and a clean version for assembling the manuscript figure.

## Install and run

```bash
python -m venv .venv && . .venv/bin/activate     # Windows: .venv\Scripts\activate
pip install -r requirements.txt

# put the input files in data/ (see data/README.md), then
python scripts/run_all.py
```

Reference files (Kinase Library matrices, UniProt proteome, Enrichr libraries) are
downloaded to `data/reference/` on the first run; everything else is written to
`results/`. The steps can also be run one at a time and all take `--config`:

```bash
python scripts/01_differential.py      # results/tables/differential_*.tsv.gz
python scripts/02_enrichment.py        # results/tables/enrichment.tsv.gz
python scripts/03_kinase_motifs.py     # motif enrichment + candidate substrates
python scripts/04_figures.py           # results/figures/figures_{descriptive,manuscript}/
```

All parameters — file names, group names, thresholds, libraries, cut-offs — live in
[`config/default.yaml`](config/default.yaml); copy it and pass `--config my.yaml`
rather than editing the code.

## Layout

```
config/default.yaml          all parameters
scripts/                     01-04 pipeline steps + run_all.py
src/map4k4_phospho/
├── config.py                config loading, paths
├── preprocess.py            reading, filtering, imputation, protein correction
├── differential.py          moderated t-test
├── enrichment.py            Reactome over-representation
├── kinase_library.py        motif scoring and motif enrichment
├── candidates.py            candidate direct substrates
├── io.py                    the tables that connect the steps
├── figversions.py           descriptive + manuscript versions of every figure
└── figures/                 one module per figure
```

## Citing the reference data

The kinase matrices are from Johnson et al., *Nature* 616:759–766 (2023) and are
released under CC BY-NC-SA 3.0 (non-commercial); the reference phosphoproteome is from
Ochoa et al., *Nat. Biotechnol.* 38:365–373 (2020). Pathway gene sets come from
Reactome via Enrichr. Please cite them when you use results from this pipeline.
