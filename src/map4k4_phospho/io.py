"""Reading and writing the intermediate tables that connect the pipeline stages.

Every stage writes gzipped TSV files to ``results/tables`` so the later scripts can
run on their own, without repeating the expensive steps.
"""

from __future__ import annotations

import pandas as pd

from .config import Config

#: contrast keys per experiment; the KO contrast is named after the KO group
EXPERIMENTS = {"inhibitor": "inhibitor", "ko": "ko"}


def contrasts(cfg: Config) -> dict[str, list[str]]:
    return {"inhibitor": list(cfg.inhibitor["contrasts"]), "ko": [cfg.ko["treatment"]]}


def experiment_of(cfg: Config, contrast: str) -> str:
    return "ko" if contrast == cfg.ko["treatment"] else "inhibitor"


def table_path(cfg: Config, name: str):
    d = cfg.results_dir / "tables"
    d.mkdir(parents=True, exist_ok=True)
    return d / f"{name}.tsv.gz"


def save_table(df: pd.DataFrame, cfg: Config, name: str) -> None:
    path = table_path(cfg, name)
    df.to_csv(path, sep="\t")
    print(f"  wrote {path.relative_to(cfg.results_dir.parent)} ({len(df)} rows)")


def load_table(cfg: Config, name: str, index_col: int | None = 0) -> pd.DataFrame:
    path = table_path(cfg, name)
    if not path.exists():
        raise FileNotFoundError(f"{path} is missing - run the earlier pipeline steps first.")
    return pd.read_csv(path, sep="\t", index_col=index_col)


def load_differential(cfg: Config) -> dict[str, pd.DataFrame]:
    """All contrasts of both experiments, keyed by contrast."""
    return {
        c: load_table(cfg, f"differential_{exp}_{c}")
        for exp, cs in contrasts(cfg).items()
        for c in cs
    }
