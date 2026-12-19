"""Run the whole pipeline: differential -> enrichment -> kinase motifs -> figures."""

from __future__ import annotations

import argparse
import runpy
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
STEPS = ["01_differential.py", "02_enrichment.py", "03_kinase_motifs.py", "04_figures.py"]


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--config", default=None, help="YAML configuration file")
    parser.add_argument("--from-step", type=int, default=1, help="start at this step (1-4)")
    args = parser.parse_args(argv)

    passthrough = ["--config", args.config] if args.config else []
    for step in STEPS[args.from_step - 1:]:
        print(f"\n{'=' * 70}\n{step}\n{'=' * 70}")
        sys.argv = [step] + passthrough
        try:
            runpy.run_path(str(HERE / step), run_name="__main__")
        except SystemExit as exc:
            if exc.code:
                print(f"{step} failed with exit code {exc.code}")
                return int(exc.code)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
