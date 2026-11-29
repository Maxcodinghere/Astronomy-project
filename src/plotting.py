"""plotting.py - one consistent, poster-readable style for every figure."""
import matplotlib
matplotlib.use("Agg") if not __import__("os").environ.get("DISPLAY") and __import__("sys").platform.startswith("linux") else None
import matplotlib.pyplot as plt


def setup_style():
    plt.rcParams.update({
        "font.size": 18, "axes.labelsize": 20, "axes.titlesize": 20,
        "xtick.labelsize": 17, "ytick.labelsize": 17, "legend.fontsize": 16,
        "lines.linewidth": 2.5, "axes.linewidth": 1.6, "figure.dpi": 100,
        "savefig.dpi": 300, "savefig.bbox": "tight", "axes.spines.top": False,
        "axes.spines.right": False, "font.family": "DejaVu Sans",
    })


def save(fig, path):
    fig.savefig(path)
    plt.close(fig)
    print("saved", path)
