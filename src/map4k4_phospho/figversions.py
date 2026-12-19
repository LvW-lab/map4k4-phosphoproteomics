"""Save every figure in two versions.

* ``figures_descriptive/``: the figure as drawn (titles, keys) plus a caption underneath (PDF + PNG)
* ``figures_manuscript/``: a clean copy for assembling manuscript figures (PDF + SVG + PNG): no overall title or caption,
  panel titles cut to their first line, Arial, editable text in PDF/SVG

Captions also go to ``figures_manuscript/figure_legends.md`` as suggested legend text.

Usage::

    from map4k4_phospho.figversions import FigVersions
    FV = FigVersions(OUT, CAPTIONS)      # CAPTIONS: {"file stem or fnmatch pattern": "caption text"}
    ...
    FV.save(OUT / "volcano.pdf")         # instead of plt.savefig(OUT / "volcano.pdf")
"""
from fnmatch import fnmatch
from pathlib import Path
import textwrap

import matplotlib.pyplot as plt
from matplotlib.text import Text

CLEAN_FONT = ["Arial", "DejaVu Sans"]
CLEAN_RC = {"pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none"}


class FigVersions:
    def __init__(self, out, captions=None, title=None):
        self.out = Path(out)
        self.dirs = {"descriptive": self.out / "figures_descriptive", "manuscript": self.out / "figures_manuscript"}
        for d in self.dirs.values():
            d.mkdir(parents=True, exist_ok=True)
        self.captions = captions or {}
        self.title = title or self.out.name
        self.legends = {}

    def caption_for(self, stem):
        if stem in self.captions:
            return self.captions[stem]
        return next((c for pat, c in self.captions.items() if fnmatch(stem, pat)), None)

    def save(self, path, *args, fig=None, **kwargs):
        """Drop-in for plt.savefig(path); extra savefig arguments are ignored."""
        fig = fig or plt.gcf()
        stem = Path(path).stem
        cap = self.caption_for(stem)

        # 1. descriptive: as drawn + caption
        cap_txt = None
        if cap:
            width = max(60, int(fig.get_figwidth() * 15))
            cap_txt = fig.text(0.01, -0.01, "\n".join(textwrap.wrap(cap, width)), ha="left", va="top",
                               fontsize=8.5, color="#333333")
        for ext in ["pdf", "png"]:
            fig.savefig(self.dirs["descriptive"] / f"{stem}.{ext}", dpi=300, bbox_inches="tight")

        # 2. manuscript: strip overall title and caption, first line of panel titles, Arial
        if cap_txt is not None:
            cap_txt.remove()
        if getattr(fig, "_suptitle", None) is not None:
            fig._suptitle.set_text("")
        for ax in fig.axes:
            for t in (ax.title, ax._left_title, ax._right_title):
                s = t.get_text()
                if "\n" in s:
                    t.set_text(s.split("\n")[0].strip())
        for t in fig.findobj(Text):
            t.set_fontfamily(CLEAN_FONT)
        with plt.rc_context(CLEAN_RC):
            for ext, dpi in [("pdf", 300), ("svg", 300), ("png", 600)]:
                fig.savefig(self.dirs["manuscript"] / f"{stem}.{ext}", dpi=dpi, bbox_inches="tight")
        plt.close(fig)

        if cap:
            self.legends[stem] = cap
            self.write_legends()

    def write_legends(self):
        lines = [f"# Suggested figure legends: {self.title}", "",
                 "Clean panels are in this folder; the same figures with titles, keys and these captions are in "
                 "`../figures_descriptive/`.", ""]
        lines += [f"**{stem}.** {cap}\n" for stem, cap in self.legends.items()]
        (self.dirs["manuscript"] / "figure_legends.md").write_text("\n".join(lines), encoding="utf-8")
