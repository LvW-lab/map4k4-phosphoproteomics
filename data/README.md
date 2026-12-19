# Input data

The raw and processed MS tables are **not** part of this repository. Put them in this
folder (or point `data_dir` in `config/default.yaml` somewhere else) with the layout
below; file names are configurable.

```
data/
├── 20250909_U251_time-ko-phospho.txt                      inhibitor, phosphosites
├── 20250909_U251_time-ko_proteome.txt                     inhibitor, proteins
├── 20260410_u251-wtvsko-phospho/
│   ├── Project_1194_Phospho_51KO-51WT.xlsx                KO clone, phosphosites
│   └── Project_1194_Proteome_51KO-51WT.xlsx               KO clone, proteins
└── reference/                                             downloaded automatically
```

## Experiment 1 — MAP4K4 inhibitor time course

Tab-separated MaxQuant/Spectronaut exports with log2 intensities, **not imputed**:

| column | content |
| --- | --- |
| `Gene` | gene name(s), `;`-separated for protein groups |
| `psite` | site id `GENE-S123` (phosphosite file only) |
| `<group>_<replicate>` | one log2 intensity column per sample, e.g. `DMSO_1`, `5min_3`, `1h_4` |

Groups are taken from the column names: the control group (`DMSO`) and the contrasts
(`5min`, `1h`) are set in the config.

## Experiment 2 — MAP4K4 KO clone vs WT

Excel exports from the facility, **already imputed** (header on the second row):

| column | content |
| --- | --- |
| `Gene_site` | site id `GENE_S123` (phosphosite file) |
| `Gene_name` | gene name (proteome file) |
| `Log2 Abundance 51 <group>_<replicate>` | one log2 abundance column per sample, e.g. `WT_1`, `KO_4` |

Values below `ko.imputed_below` (default log2 11.5) are treated as imputed.

## Reference files

`data/reference/` is filled on the first run and can be deleted at any time:

* the Kinase Library Ser/Thr matrices, favourability table, kinome annotation and the
  Ochoa reference phosphoproteome, extracted from the `kinase-library` wheel on PyPI
  (Johnson et al., *Nature* 2023; matrices are CC BY-NC-SA 3.0),
* the reviewed human UniProt proteome (FASTA), used for sequence windows,
* the cached Enrichr gene set libraries (GMT).
