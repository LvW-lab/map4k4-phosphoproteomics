"""Colours and labels shared by the figure modules."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import seaborn as sns
from matplotlib.colors import ListedColormap, to_rgb

# Labels of the three comparisons. "KO" and the inhibitor time points come from
# separate experiments and are only ever compared by direction.
COMPARISON_LABEL = {"5min": "Inhibitor 5 min", "1h": "Inhibitor 1 h", "KO": "KO clone"}
COMPARISON_ORDER = ["5min", "1h", "KO"]
COMPARISON_COLOR = {"5min": "#9ecae1", "1h": "#2171b5", "KO": "#4d4d4d"}

UP = "#b2182b"
DOWN = "#2166ac"
NOT_SIGNIFICANT = "#cfcfcf"
BOTH_DIRECTIONS = "#1b9e77"  # motif enriched among sites going up *and* down

MAP4K4_LABEL = {"HGK": "MAP4K4", "MINK": "MINK1"}


def kinase_name(matrix_name: str) -> str:
    """Kinase Library matrix name -> the gene name used in the manuscript."""
    return MAP4K4_LABEL.get(matrix_name, matrix_name)


def fdr_colormap(cap: float, grey_below: float = 0.1) -> ListedColormap:
    """Grey below ``grey_below`` FDR, then a sequential scale up to ``cap``."""
    n_grey = int(round(512 * -np.log10(grey_below) / cap))
    return ListedColormap(
        np.vstack(
            [
                plt.cm.Greys(np.linspace(0.04, 0.28, n_grey)),
                sns.color_palette("rocket_r", as_cmap=True)(np.linspace(0.15, 1, 512 - n_grey)),
            ]
        )
    )


def readable_text_colour(rgba) -> str:
    """Black or white, whichever reads better on the given fill colour."""
    r, g, b = to_rgb(rgba)
    return "white" if 0.2126 * r + 0.7152 * g + 0.0722 * b < 0.45 else "black"


def apply_theme() -> None:
    sns.set_theme(style="ticks", context="notebook")
