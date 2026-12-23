"""Figure style: one palette and one set of rules for every figure in the report.

Static print figures, so there is no hover layer and one colour mode; axis and
direct labels stand in for a table view.

Colours are from a palette validated for colour-vision deficiency: categorical
slots 1-3 (only three series are ever on screen at once - the three methods), a
single-hue ramp for magnitudes, and a blue <-> grey <-> red diverging ramp for
signed scores, where the neutral midpoint has to read as "no effect".
"""
from __future__ import annotations

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm

# Categorical slots in fixed order. Never cycled, never reassigned by rank.
SERIES = {
    "connectivity": "#257de0",  # slot 1, blue
    "correlation": "#f47230",   # slot 2, orange
    "ridge": "#00b894",         # slot 3, aqua
}

TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
SURFACE = "#ffffff"
GRID = "#e4e4e4"

# Signed scores: two poles that read as opposite, neutral grey midpoint.
DIVERGING = LinearSegmentedColormap.from_list(
    "cytomap_div",
    ["#0e3d7e", "#257de0", "#9dc8f7", "#efefef", "#f4a6a6", "#ec4647", "#9c1f20"],
)
# Magnitudes: one hue, light -> dark.
SEQUENTIAL = LinearSegmentedColormap.from_list(
    "cytomap_seq", ["#cce3fd", "#84b9f3", "#338ced", "#2370cd", "#0e3d7e"]
)


def use_paper_style() -> None:
    """IEEE-ish: small type, recessive axes, no chartjunk."""
    mpl.rcParams.update({
        "figure.facecolor": SURFACE,
        "axes.facecolor": SURFACE,
        "savefig.facecolor": SURFACE,
        "font.size": 8,
        "axes.labelsize": 8,
        "axes.titlesize": 9,
        "xtick.labelsize": 7,
        "ytick.labelsize": 7,
        "legend.fontsize": 7,
        "axes.labelcolor": TEXT_PRIMARY,
        "text.color": TEXT_PRIMARY,
        "xtick.color": TEXT_SECONDARY,
        "ytick.color": TEXT_SECONDARY,
        "axes.edgecolor": GRID,
        "axes.linewidth": 0.6,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "grid.color": GRID,
        "grid.linewidth": 0.5,
        "legend.frameon": False,
        "lines.linewidth": 1.4,
        "figure.dpi": 150,
        "savefig.dpi": 300,
        "savefig.bbox": "tight",
    })


def signed_norm(vmax: float) -> TwoSlopeNorm:
    """Diverging norm centred on zero, so grey always means 'no effect'."""
    vmax = float(max(abs(vmax), 1e-6))
    return TwoSlopeNorm(vmin=-vmax, vcenter=0.0, vmax=vmax)


def bare(ax) -> None:
    """Heatmap axes: no ticks, no frame."""
    ax.tick_params(length=0)
    for s in ax.spines.values():
        s.set_visible(False)


def save(fig, path) -> None:
    """Write .png for the draft and .pdf for the camera-ready."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)
    fig.savefig(path.with_suffix(".pdf"))
    print(f"  -> {path.name} (+ .pdf)")
    plt.close(fig)
