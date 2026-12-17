"""Publication figures. Every panel is drawn from a results table, never from
numbers typed in by hand, so a figure cannot drift away from the data behind it.
"""
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

DPI = 300

# colourblind-safe, consistent across every figure
PALETTE = {
    "M0_rules": "#6E7B8B",
    "M1_genes": "#4C72B0",
    "M2_dosage": "#DD8452",
    "M3_promoter": "#55A868",
    "M4_porin": "#C44E52",
    "random": "#8C8C8C",
    "blocked": "#1F3B57",
}

LABELS = {
    "M0_rules": "M0 rules",
    "M1_genes": "M1 genes",
    "M2_dosage": "M2 +dosage",
    "M3_promoter": "M3 +IS/promoter",
    "M4_porin": "M4 +porin",
}


def style():
    plt.rcParams.update(
        {
            "figure.dpi": 110,
            "savefig.dpi": DPI,
            "font.size": 9,
            "axes.titlesize": 10,
            "axes.labelsize": 9,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.grid": True,
            "grid.alpha": 0.25,
            "grid.linewidth": 0.6,
            "legend.frameon": False,
            "figure.autolayout": False,
        }
    )


def save(fig, outdir, name):
    """Writes both raster and vector, as journals ask."""
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    for ext in ("png", "svg"):
        fig.savefig(outdir / f"{name}.{ext}", bbox_inches="tight", dpi=DPI)
    plt.close(fig)
    return outdir / f"{name}.png"


def annotate_n(ax, n, where=(0.02, 0.96)):
    ax.text(
        *where,
        f"n = {n}",
        transform=ax.transAxes,
        ha="right" if where[0] > 0.5 else "left",
        va="top",
        fontsize=8,
        color="#444444",
    )
