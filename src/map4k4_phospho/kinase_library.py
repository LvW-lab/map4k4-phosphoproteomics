"""Kinase motif scoring with the Kinase Library (Johnson et al., Nature 2023).

The published position-specific scoring matrices are used as data and the scoring
is re-implemented here, because the official ``kinase-library`` package requires a
newer Python than this pipeline targets. Matrices are released under
CC BY-NC-SA 3.0: cite Johnson et al. 2023 when you use them.

Scoring, per site and kinase:

1. take the 15-residue window centred on the phosphoacceptor (positions -7..+7);
2. sum the matrix log2 values of the residues at positions -5..+4, plus the
   kinase's log2 preference for serine or threonine at position 0;
3. convert the score to a percentile against ~82,000 reference human phosphosites
   (Ochoa et al. 2020), which makes kinases comparable with each other;
4. rank the kinases per site; a site is "assigned" to its N best-matching kinases.
"""

from __future__ import annotations

import gzip
import io
import re
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
from statsmodels.stats.multitest import multipletests

POSITIONS = [-5, -4, -3, -2, -1, 1, 2, 3, 4]
AMINO_ACIDS = "PGACSTVILMFYWHKRQNDE"
CENTRE = 7  # index of the phosphoacceptor in a 15-mer

_KL_FILES = [
    "matrices/ser_thr/ser_thr_all_log2_matrices.tsv",
    "matrices/ser_thr/st_favorability.tsv",
    "kinase_data/kinome_information.tsv",
    "substrates/ochoa/phosphoproteome_ser_thr.txt",
]
_UNIPROT_URL = (
    "https://rest.uniprot.org/uniprotkb/stream?compressed=true&format=fasta"
    "&query=%28organism_id%3A9606%29+AND+%28reviewed%3Atrue%29"
)


# ------------------------------------------------------------------- downloads
def fetch_kinase_library(reference_dir: Path, version: str = "1.8.0") -> Path:
    """Extract the matrices from the ``kinase-library`` wheel on PyPI (once)."""
    out = reference_dir / f"kinase_library_{version}"
    if all((out / Path(f).name).exists() for f in _KL_FILES):
        return out
    out.mkdir(parents=True, exist_ok=True)
    meta = requests.get(f"https://pypi.org/pypi/kinase-library/{version}/json", timeout=60).json()
    url = next(u["url"] for u in meta["urls"] if u["filename"].endswith(".whl"))
    print(f"  downloading Kinase Library {version}: {url}")
    whl = zipfile.ZipFile(io.BytesIO(requests.get(url, timeout=600).content))
    for f in _KL_FILES:
        (out / Path(f).name).write_bytes(whl.read(f"kinase_library/databases/{f}"))
    (out / "LICENSE_CC-BY-NC-SA-3.0.txt").write_bytes(
        whl.read(f"kinase_library-{version}.dist-info/licenses/LICENSE")
    )
    return out


def fetch_uniprot(reference_dir: Path) -> Path:
    """Reviewed human proteome, used for sites the reference set does not cover."""
    path = reference_dir / "uniprot_human_reviewed.fasta.gz"
    if not path.exists():
        print("  downloading the reviewed human UniProt proteome")
        path.write_bytes(requests.get(_UNIPROT_URL, timeout=600).content)
    return path


def read_fasta_gz(path: Path) -> dict[str, str]:
    """Gene name -> sequence (the first entry of each gene wins)."""
    seqs: dict[str, str] = {}
    name, buf = None, []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs.setdefault(name, "".join(buf))
                m = re.search(r" GN=(\S+)", line)
                name, buf = (m.group(1) if m else None), []
            else:
                buf.append(line.strip())
    if name:
        seqs.setdefault(name, "".join(buf))
    return seqs


# --------------------------------------------------------------------- scoring
@dataclass
class KinaseLibrary:
    """The matrices plus the reference distribution used for percentiles."""

    matrices: pd.DataFrame  # kinases x (position, residue) log2 values
    kinome: pd.DataFrame  # kinase annotation (family etc.)
    weights: np.ndarray  # (180, n_kinases)
    log_fav_s: np.ndarray
    log_fav_t: np.ndarray
    reference_scores: np.ndarray  # sorted scores of the reference phosphoproteome
    reference_windows: pd.Series  # (gene, position) -> 15-mer

    @property
    def kinases(self) -> pd.Index:
        return self.matrices.index

    def score(self, windows: list[str]) -> np.ndarray:
        """Raw log2 scores of 15-mers; '_' marks positions outside the protein."""
        X = np.zeros((len(windows), len(POSITIONS) * len(AMINO_ACIDS)), dtype=np.float32)
        for i, w in enumerate(windows):
            w = w.upper()
            for j, p in enumerate(POSITIONS):
                k = AMINO_ACIDS.find(w[CENTRE + p])
                if k >= 0:
                    X[i, j * len(AMINO_ACIDS) + k] = 1
        S = X @ self.weights
        centre = np.array([w[CENTRE].upper() for w in windows])[:, None]
        return S + np.where(centre == "S", self.log_fav_s, self.log_fav_t)

    def percentile(self, scores: np.ndarray) -> np.ndarray:
        """Percentile of each score within the reference distribution of that kinase."""
        ref = self.reference_scores
        cols = [np.searchsorted(ref[:, k], scores[:, k], side="right") for k in range(scores.shape[1])]
        return np.column_stack(cols) / len(ref) * 100

    def table(self, windows: list[str], index) -> tuple[pd.DataFrame, pd.DataFrame]:
        """Percentiles and ranks (1 = best match) for every site and kinase."""
        pct = pd.DataFrame(self.percentile(self.score(windows)), index=index, columns=self.kinases)
        rank = pct.rank(axis=1, ascending=False, method="min")
        return pct, rank


def load_kinome(reference_dir: Path, version: str = "1.8.0") -> pd.DataFrame:
    """Kinase annotation only (family, group), without building the score reference."""
    kl_dir = fetch_kinase_library(reference_dir, version)
    return pd.read_csv(kl_dir / "kinome_information.tsv", sep="\t").set_index("MATRIX_NAME")


def load(reference_dir: Path, version: str = "1.8.0") -> KinaseLibrary:
    """Load the matrices and build the reference score distribution."""
    kl_dir = fetch_kinase_library(reference_dir, version)
    matrices = pd.read_csv(kl_dir / "ser_thr_all_log2_matrices.tsv", sep="\t", index_col=0)
    favourability = pd.read_csv(kl_dir / "st_favorability.tsv", sep="\t", index_col=0).reindex(matrices.index)
    kinome = pd.read_csv(kl_dir / "kinome_information.tsv", sep="\t").set_index("MATRIX_NAME")
    ochoa = pd.read_csv(kl_dir / "phosphoproteome_ser_thr.txt", sep="\t")

    weights = matrices[[f"{p}{a}" for p in POSITIONS for a in AMINO_ACIDS]].values.T
    lib = KinaseLibrary(
        matrices=matrices,
        kinome=kinome,
        weights=weights,
        log_fav_s=np.log2(favourability["s"].values),
        log_fav_t=np.log2(favourability["t"].values),
        reference_scores=np.empty((0, 0)),
        reference_windows=ochoa.dropna(subset=["gene"])
        .drop_duplicates(["gene", "position"])
        .set_index(["gene", "position"])["ORIGINAL_Sequence"],
    )
    lib.reference_scores = np.sort(lib.score(ochoa["ORIGINAL_Sequence"].tolist()), axis=0)
    print(f"  {len(matrices)} Ser/Thr kinase matrices; reference phosphoproteome: {len(ochoa)} sites")
    return lib


# --------------------------------------------------------------- site windows
def site_window(
    gene: str, residue: str, position: int, lib: KinaseLibrary, proteome: dict[str, str]
) -> tuple[str | None, str]:
    """15-mer around a site, from the reference set or from UniProt."""
    w = lib.reference_windows.get((gene, position))
    if isinstance(w, str) and w[CENTRE] == residue:
        return w, "reference"
    seq = proteome.get(gene)
    if seq and position <= len(seq) and seq[position - 1] == residue:
        padded = "_" * CENTRE + seq + "_" * CENTRE
        return padded[position - 1 : position + 2 * CENTRE], "uniprot"
    return None, "unmapped"


def score_experiment(
    stats_table: pd.DataFrame, lib: KinaseLibrary, proteome: dict[str, str]
) -> dict[str, pd.DataFrame | pd.Series]:
    """Percentiles and ranks for all Ser/Thr sites of one experiment.

    Tyrosine sites are dropped (the matrices are Ser/Thr only) and a site reported
    by several peptides is kept once, with its most significant result.
    """
    st = stats_table[stats_table.res.isin(["S", "T"])]
    st = st.sort_values("P.Value")
    st = st[~pd.Series(list(zip(st.Gene, st.res, st.pos)), index=st.index).duplicated()]
    found = [site_window(g, r, p, lib, proteome) for g, r, p in zip(st.Gene, st.res, st.pos)]
    windows = pd.Series([w for w, _ in found], index=st.index)
    sources = pd.Series([s for _, s in found], index=st.index)
    print(f"  {len(st)} S/T sites -> windows: {sources.value_counts().to_dict()}")
    windows = windows.dropna()
    pct, rank = lib.table(windows.tolist(), windows.index)
    return {"window": windows, "pct": pct, "rank": rank}


# ------------------------------------------- differential phosphorylation (DPA)
def motif_enrichment(
    stats_table: pd.DataFrame, rank: pd.DataFrame, top_n: int, fdr_cut: float
) -> pd.DataFrame:
    """Per kinase: is its motif over-represented among regulated sites?

    One-sided Fisher's exact test of assigned sites among sites going up (or down)
    versus unregulated sites, Benjamini-Hochberg across all kinases. ``lff`` is the
    log2 frequency factor (Haldane-corrected only for the effect size, not the test).
    """
    d = stats_table.reindex(rank.index)
    assigned = rank <= top_n
    background = (d.reg == "unreg").values

    out = {}
    for direction in ("up", "down"):
        fg = (d.reg == direction).values
        a, c = assigned[fg].sum(), assigned[background].sum()
        tab = pd.DataFrame({"a": a, "b": fg.sum() - a, "c": c, "d": background.sum() - c})
        corrected = tab.where(tab.min(axis=1) > 0, tab + 0.5, axis=0)
        lff = np.log2(
            (corrected.a / (corrected.a + corrected.b)) / (corrected.c / (corrected.c + corrected.d))
        )
        p = [stats.fisher_exact([[r.a, r.b], [r.c, r.d]], alternative="greater")[1] for r in tab.itertuples()]
        out[direction] = pd.DataFrame(
            {
                "n_fg": fg.sum(),
                "fg_count": a,
                "bg_count": c,
                "lff": lff,
                "p": p,
                "fdr": multipletests(p, method="fdr_bh")[1],
            }
        )

    res = out["up"].add_suffix("_up").join(out["down"].add_suffix("_down"))
    up_better = res.p_up <= res.p_down
    res["signed_lff"] = np.where(up_better, res.lff_up, -res.lff_down)
    res["best_fdr"] = np.where(up_better, res.fdr_up, res.fdr_down)
    res["contradicting"] = (res.fdr_up < fdr_cut) & (res.fdr_down < fdr_cut)
    # ranking score used in the figures: effect size weighted by significance
    for direction in ("up", "down"):
        res[f"score_{direction}"] = res[f"lff_{direction}"] * -np.log10(
            res[f"p_{direction}"].clip(lower=1e-300)
        )
        res[f"rank_{direction}"] = res[f"score_{direction}"].rank(ascending=False, method="min").astype(int)
    return res
