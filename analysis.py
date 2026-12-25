"""Reproduce the synthetic study. Run from the repository root."""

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
    fig.text(0.95, 0.92, "SYNTHETIC DATA", color=GRAY, ha="right", fontsize=10)
    fig.text(0.045, 0.815, title, weight="bold", fontsize=21)
    for ax in (a, b):
        ax.grid(axis="y", color="#e6edf0")
    return fig, a, b


def finish(fig, note):
    fig.text(0.045, 0.032, note, fontsize=10, color=GRAY)
    fig.savefig("figure.png", dpi=135, facecolor="white")
    plt.close(fig)


from scipy.optimize import curve_fit


def curve(x, low, high, mid, hill):
    """Four-parameter inhibition curve, with mid in log10 micromolar."""
    return low + (high - low) / (1 + 10 ** ((x - mid) * hill))


def simulate():
    rng = np.random.default_rng(513)
    rows = []
    for drug, mid in zip("ABC", [-0.6, 0.35, 2.5]):
        for plate in range(1, 7):
            shift = rng.normal(0, 0.09)
            for x in np.linspace(-3, 1, 11):
                for rep in range(3):
                    y = curve(x, 5, 98, mid + shift, 1.2) + rng.normal(0, 3)
                    rows.append((drug, plate, rep + 1, 10**x, y))
    return pd.DataFrame(
        rows, columns=["compound", "plate", "well", "dose_uM", "activity_pct"]
    )


def estimate(frame):
    """Report a midpoint only if observed means bracket 50% activity."""
    m = frame.groupby("dose_uM").activity_pct.mean()
    if m.min() >= 50 or m.max() <= 50:
        return np.nan
    fit, _ = curve_fit(
        curve,
        np.log10(m.index),
        m,
        p0=[5, 99, -0.3, 1],
        bounds=([-15, 70, -3, 0.2], [30, 120, 1, 4]),
    )
    return 10 ** fit[2]


def run():
    data = simulate()
    data.to_csv("data.csv", index=False)
    fig, a, b = canvas(
        "01    /    Quantitative pharmacology",
        "Which curves support a potency estimate?",
    )
    rows = []
    for drug, g in data.groupby("compound"):
        c = dict(A=SEA, B=INK, C=GOLD)[drug]
        m = g.groupby("dose_uM").activity_pct.mean()
        a.plot(m.index, m, "o-", color=c, label=drug, ms=5)
        estimates = np.array([estimate(s) for _, s in g.groupby("plate")])
        valid = estimates[np.isfinite(estimates)]
        if len(valid) == 6:
            rng = np.random.default_rng(621)
            boot = np.median(rng.choice(valid, (3000, 6)), axis=1)
            q = np.quantile(boot, [0.025, 0.975])
            med = np.median(valid)
            j = len(rows)
            b.hlines(j, *q, color=c, lw=4)
            b.scatter(
                valid, j + np.linspace(-0.11, 0.11, 6), facecolor="white", edgecolor=c
            )
            b.scatter(med, j, c=c, s=60, zorder=5)
            rows.append([drug, med, *q, "estimated"])
        else:
            rows.append([drug, np.nan, np.nan, np.nan, "unresolved"])
    a.set(
        xscale="log",
        xlabel="Concentration (µM)",
        ylabel="Residual activity (%)",
        title="Mean activity by concentration",
    )
    a.axhline(50, c=GRAY, ls=":", lw=1)
    a.legend(frameon=False, ncol=3, loc="lower left")
    b.set(
        yticks=[0, 1, 2],
        yticklabels=list("ABC"),
        ylim=(2.6, -0.6),
        xscale="log",
        xlim=(0.1, 5),
        xlabel="Relative IC50 (µM)",
        title="Plate-level midpoint estimates",
    )
    b.text(0.14, 2, "No observed 50% crossing", va="center", color=GOLD)
    finish(
        fig,
        "Six independent simulated plates per compound  •  Hollow dots show individual fits. Bars show 95% percentile bootstrap intervals for the median.",
    )
    out = pd.DataFrame(
        rows, columns=["compound", "IC50_uM", "lower", "upper", "status"]
    )
    out.to_csv("results.csv", index=False)
    return out


if __name__ == "__main__":
    print(run().to_string(index=False))
