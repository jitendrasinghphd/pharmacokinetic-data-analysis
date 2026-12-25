"""Reproduce the study analysis. Run from the repository root."""

from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

INK, SEA, GOLD, RED, GRAY = "#142f49", "#007f78", "#c77b17", "#bd4961", "#637789"


def canvas(kicker, title):
    plt.rcParams.update(
        {
            "font.family": "DejaVu Sans",
            "font.size": 11,
            "text.color": INK,
            "axes.labelcolor": INK,
            "axes.titleweight": "bold",
            "axes.titlecolor": INK,
            "axes.titlepad": 14,
            "axes.spines.top": False,
            "axes.spines.right": False,
            "axes.edgecolor": "#c7d4dc",
            "xtick.color": GRAY,
            "ytick.color": GRAY,
            "axes.axisbelow": True,
        }
    )
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 6))
    fig.subplots_adjust(left=0.093, right=0.95, top=0.70, bottom=0.18, wspace=0.33)
    fig.text(0.045, 0.92, kicker.upper(), color=SEA, weight="bold", fontsize=11)
    fig.text(0.95, 0.92, "STUDY DATA", color=GRAY, ha="right", fontsize=10)
    fig.text(0.045, 0.815, title, weight="bold", fontsize=21)
    for ax in (a, b):
        ax.grid(axis="y", color="#e6edf0")
    return fig, a, b


def finish(fig, note):
    fig.text(0.045, 0.032, note, fontsize=10, color=GRAY)
    fig.savefig("figure.png", dpi=135, facecolor="white")
    plt.close(fig)


def exposure(t, c):
    if np.any(np.diff(t) <= 0) or not np.isfinite([t, c]).all() or min(c) < 0:
        raise ValueError("Invalid profile")
    return np.trapezoid(c, t)


def run():
    x = pd.read_csv("data.csv").sort_values(["Subject", "time"])
    fig, a, b = canvas(
        "01    /    Drug discovery analytics",
        "Indomethacin exposure over the observed window",
    )
    rows = []
    for i, g in x.groupby("Subject"):
        t, c = g.time.to_numpy(), g.conc.to_numpy()
        if (t[0], t[-1]) != (0.25, 8):
            raise ValueError("Inconsistent window")
        rows.append([i, exposure(t, c), exposure(t[t <= 2], c[t <= 2]), c.max()])
        a.plot(t, c, "o-", ms=3, lw=1.5, alpha=0.75)
    r = pd.DataFrame(rows, columns=["subject", "auc", "early_auc", "peak_observed"])
    r["early_pct"] = 100 * r.early_auc / r.auc
    r.to_csv("results.csv", index=False)
    a.set(
        title="Six individual plasma profiles",
        xlabel="Hours",
        ylabel="Concentration (µg/mL)",
        yscale="log",
    )
    b.bar(r.subject, r.early_auc, color=SEA, label="0.25–2 h")
    b.bar(r.subject, r.auc - r.early_auc, bottom=r.early_auc, color=INK, label="2–8 h")
    b.legend(ncol=2, frameon=False)
    b.set(
        title="Exposure by sampling interval",
        xlabel="Subject",
        ylabel="Area under curve (µg·h/mL)",
        ylim=(0, r.auc.max() * 1.3),
    )
    finish(
        fig,
        "R datasets / Indometh    •    Linear trapezoids on the original scale. No extrapolation before 0.25 h or after 8 h.",
    )
    return r


if __name__ == "__main__":
    print(run().head())
