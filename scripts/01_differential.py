"""Step 1: preprocess both experiments and test for differential phosphorylation.

Writes, to ``results/tables``:

* ``differential_<experiment>_<contrast>``  protein-corrected phosphosite statistics
* ``proteome_<experiment>_<contrast>``      the same test on protein level
* ``map4k4_sites_ko`` / ``samples_ko``      MAP4K4's own sites (supplementary figure A)
* ``differential_summary``                  regulated sites per contrast
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))

from map4k4_phospho import differential, io, preprocess  # noqa: E402
from map4k4_phospho.config import add_config_argument, load_config  # noqa: E402


def main(argv: list[str] | None = None) -> int:
    parser = add_config_argument(argparse.ArgumentParser(description=__doc__))
    cfg = load_config(parser.parse_args(argv).config)

    experiments = {
        "inhibitor": preprocess.load_inhibitor(
            cfg.data_file(cfg.inhibitor["phospho"]),
            cfg.data_file(cfg.inhibitor["proteome"]),
            cfg.inhibitor,
        ),
        "ko": preprocess.load_ko(
            cfg.data_file(cfg.ko["phospho"]), cfg.data_file(cfg.ko["proteome"]), cfg.ko
        ),
    }

    summary = {}
    for name, exp in experiments.items():
        for contrast, r in differential.run(exp, cfg.thresholds).items():
            io.save_table(r, cfg, f"differential_{name}_{contrast}")
            summary[contrast] = {
                "sites": len(r),
                "up": int((r.reg == "up").sum()),
                "down": int((r.reg == "down").sum()),
                "present/absent flagged": int(r.onoff.sum()),
            }
        for contrast, r in differential.run_proteome(exp, cfg.thresholds).items():
            io.save_table(r, cfg, f"proteome_{name}_{contrast}")

    ko = experiments["ko"]
    own = ko.sites_raw[ko.site_gene.reindex(ko.sites_raw.index).values == "MAP4K4"]
    io.save_table(own, cfg, "map4k4_sites_ko")
    io.save_table(ko.groups.rename("group").to_frame(), cfg, "samples_ko")
    io.save_table(pd.DataFrame(summary).T, cfg, "differential_summary")
    print(pd.DataFrame(summary).T.to_string())
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
