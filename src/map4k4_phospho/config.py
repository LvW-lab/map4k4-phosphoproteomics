"""Configuration loading and the output directory layout."""

from __future__ import annotations

import argparse
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import yaml

REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_CONFIG = REPO_ROOT / "config" / "default.yaml"


@dataclass
class Config:
    """Parsed configuration plus the resolved directories."""

    raw: dict[str, Any]
    path: Path
    data_dir: Path
    results_dir: Path
    reference_dir: Path
    figures_dir: Path = field(init=False)

    def __post_init__(self) -> None:
        self.figures_dir = self.results_dir / "figures"

    # -- sections -----------------------------------------------------------
    def __getitem__(self, key: str) -> Any:
        return self.raw[key]

    @property
    def inhibitor(self) -> dict[str, Any]:
        return self.raw["inhibitor"]

    @property
    def ko(self) -> dict[str, Any]:
        return self.raw["ko"]

    @property
    def thresholds(self) -> dict[str, Any]:
        return self.raw["thresholds"]

    @property
    def enrichment(self) -> dict[str, Any]:
        return self.raw["enrichment"]

    @property
    def kinase_library(self) -> dict[str, Any]:
        return self.raw["kinase_library"]

    # -- helpers ------------------------------------------------------------
    def data_file(self, relative: str) -> Path:
        """Absolute path of an input file, and a clear error if it is missing."""
        p = self.data_dir / relative
        if not p.exists():
            raise FileNotFoundError(
                f"input file not found: {p}\n"
                f"The raw data are not part of this repository; see data/README.md."
            )
        return p

    def ensure_dirs(self) -> None:
        for d in (self.results_dir, self.reference_dir, self.figures_dir):
            d.mkdir(parents=True, exist_ok=True)


def load_config(path: str | Path | None = None) -> Config:
    """Read a YAML config; relative paths resolve against the repository root."""
    path = Path(path) if path else DEFAULT_CONFIG
    raw = yaml.safe_load(path.read_text(encoding="utf-8"))

    def resolve(key: str) -> Path:
        p = Path(raw[key])
        return p if p.is_absolute() else (REPO_ROOT / p)

    cfg = Config(
        raw=raw,
        path=path,
        data_dir=resolve("data_dir"),
        results_dir=resolve("results_dir"),
        reference_dir=resolve("reference_dir"),
    )
    cfg.ensure_dirs()
    return cfg


def add_config_argument(parser: argparse.ArgumentParser) -> argparse.ArgumentParser:
    parser.add_argument(
        "--config",
        default=None,
        help=f"YAML configuration file (default: {DEFAULT_CONFIG.relative_to(REPO_ROOT)})",
    )
    return parser
