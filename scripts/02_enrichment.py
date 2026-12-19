"""Step 2: Reactome over-representation analysis of the regulated phosphoproteins.

Reads the differential tables of step 1 and writes ``results/tables/enrichment``:
one row per term, comparison and direction, with the FDR computed over all tested
terms of the library.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from map4k4_phospho import enrichment, io  # noqa: E402
from map4k4_phospho.config import add_config_argument, load_config  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__))
    cfg = load_config(parser.parse_args(argv).config)

    results = io.load_differential(cfg)
    table = enrichment.run(results, cfg.enrichment, cfg.reference_dir / "enrichr")
    if table.empty:
        print("no enriched terms")
        return 1
    io.save_table(table.reset_index(drop=True), cfg, "enrichment")

    top = table[table.Gene_set == "REACTOME"].sort_values("P-value").groupby("compartment").head(3)
    print(top[["compartment", "Term", "Overlap", "P-value", "FDR_all_terms"]].to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
