"""User-defined publication plotting defaults for Matplotlib and Seaborn.

Import and call set_paper_style() before plotting; apply_paper_style(ax)
for each applicable plot axis. Default heatmap cmap: HEATMAP_CMAP ("vlag").

Dependencies: matplotlib, seaborn
"""

import matplotlib as mpl
import matplotlib.pyplot as plt
import seaborn as sns

# Original color palettes; indices and order must be preserved.
set3_colors = sns.color_palette("Set3", 12)
tab20c_colors = sns.color_palette("tab20c", 20)
set2_colors = sns.color_palette("Set2", 8)
tab20_colors = sns.color_palette("tab20", 20)
tab20b_colors = sns.color_palette("tab20b", 20)

paper_palette = (
    [set3_colors[0]]
    + [tab20c_colors[7]]
    + set3_colors[2:8]
    + [set2_colors[6]]
    + set3_colors[9:-1]
    + [tab20_colors[17]]
)

HEATMAP_CMAP = "vlag"


def set_paper_style(font_size=8):
    """Set the original user's paper-wide Matplotlib style."""
    plt.style.use("default")

    mpl.rcParams["font.family"] = ["Liberation Sans", "DejaVu Sans"]
    mpl.rcParams["pdf.fonttype"] = 42
    mpl.rcParams["ps.fonttype"] = 42

    mpl.rcParams["font.size"] = font_size
    mpl.rcParams["axes.labelsize"] = font_size
    mpl.rcParams["axes.titlesize"] = font_size
    mpl.rcParams["xtick.labelsize"] = font_size
    mpl.rcParams["ytick.labelsize"] = font_size
    mpl.rcParams["legend.fontsize"] = font_size

    mpl.rcParams["axes.linewidth"] = 0.5
    mpl.rcParams["xtick.major.width"] = 0.5
    mpl.rcParams["ytick.major.width"] = 0.5


def apply_paper_style(
    ax,
    grid_axis=None,
    remove_top_right=True,
    tick_size=8,
):
    """Apply the original user's individual-axis styling."""
    if remove_top_right:
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)

    ax.spines["left"].set_linewidth(0.5)
    ax.spines["bottom"].set_linewidth(0.5)

    ax.tick_params(axis="both", labelsize=tick_size, width=0.5)

    if grid_axis is not None:
        ax.grid(axis=grid_axis, ls="--", lw=0.5, alpha=0.35)
        ax.set_axisbelow(True)

    return ax


__all__ = [
    "set3_colors", "tab20c_colors", "set2_colors", "tab20_colors", "tab20b_colors",
    "paper_palette", "HEATMAP_CMAP", "set_paper_style", "apply_paper_style",
]
