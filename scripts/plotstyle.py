import logging

import matplotlib as mpl
import pandas as pd

INK = "#1b1b1b"
GREY = "#6b6b6b"
LIGHT = "#a9a9a9"
FAINT = "#d4d4d4"
ACCENT = "#8a1c1c"

SHADES = [LIGHT, "#8c8c8c", GREY, "#3f3f3f", INK]
MARKERS = ["o", "s", "^", "D", "v"]


def apply():
    logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
    mpl.rcParams.update({
        "font.family": "serif",
        "font.serif": ["cmr10", "Times New Roman", "DejaVu Serif"],
        "mathtext.fontset": "cm",
        "axes.formatter.use_mathtext": True,
        "axes.titlepad": 5,
        "font.size": 10,
        "axes.titlesize": 10,
        "axes.labelsize": 10,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.edgecolor": INK,
        "xtick.color": INK,
        "ytick.color": INK,
        "axes.linewidth": 0.6,
        "axes.grid": False,
        "axes.prop_cycle": mpl.cycler(color=[INK, GREY, LIGHT]),
        "xtick.direction": "in",
        "ytick.direction": "in",
        "xtick.top": True,
        "ytick.right": True,
        "xtick.minor.visible": True,
        "ytick.minor.visible": True,
        "xtick.major.size": 3.5,
        "ytick.major.size": 3.5,
        "xtick.minor.size": 1.8,
        "ytick.minor.size": 1.8,
        "xtick.major.width": 0.6,
        "ytick.major.width": 0.6,
        "xtick.minor.width": 0.5,
        "ytick.minor.width": 0.5,
        "lines.linewidth": 1.0,
        "lines.markersize": 4.5,
        "lines.markeredgewidth": 0.8,
        "legend.frameon": False,
        "legend.handlelength": 2.2,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.dpi": 200,
        "svg.fonttype": "path",
        "svg.hashsalt": "chain",
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.04,
    })


def title(ax, label, text=""):
    ax.set_title(f"{label}  {text}".strip(), loc="left", fontsize=9.5)


def envelope(t, y, window):
    s = pd.Series(y)
    n = max(int(round(window / (t[1] - t[0]))), 1)
    return s.rolling(n, center=True, min_periods=1).min().to_numpy(), s.rolling(n, center=True, min_periods=1).max().to_numpy()


def tidy(fig):
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            if axis.get_scale() == "log":
                axis.set_minor_formatter(mpl.ticker.NullFormatter())
