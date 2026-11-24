#!/usr/bin/env python3
"""Additional IGHV tissue summary with explicit replicate and PBMC-day encodings."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


HERE = Path(__file__).absolute().parent
SOURCE = HERE.parent / "replicate_feature_frequencies.csv"
OUTPUT = HERE / "IGHV_within_tissue_replicate_frequency_colored_summary.png"
TISSUES = ("CPPdofS", "CPP", "DPP1", "DPP2", "ILN", "JLN", "PBMC")
REP_COLORS = {"Replicate 1": "#0072B2", "Replicate 2": "#E69F00", "Mean": "#7B2CBF"}
DAY_COLORS = {"D7": "#0072B2", "D30": "#E69F00", "D37": "#009E73",
              "D44": "#CC79A7", "D51": "#D55E00"}
MARKERS = {"Replicate 1": "o", "Replicate 2": "^", "Mean": "D"}


def deterministic_jitter(n, width=.055):
    if n <= 1:
        return np.zeros(n)
    return np.linspace(-width, width, n)


def main():
    df = pd.read_csv(SOURCE, dtype={"animal": str})
    df = df[df.analysis == "ighv"].copy()
    long = []
    for row in df.itertuples():
        a, b = float(row.rep_a_frequency_pct), float(row.rep_b_frequency_pct)
        long.extend([
            (row.animal, row.tissue, row.day, row.feature, "Replicate 1", a),
            (row.animal, row.tissue, row.day, row.feature, "Replicate 2", b),
            (row.animal, row.tissue, row.day, row.feature, "Mean", (a + b) / 2),
        ])
    dat = pd.DataFrame(long, columns=["animal", "tissue", "day", "feature", "series", "frequency"])
    # Zero-frequency calls cannot be displayed on the log scale.
    dat = dat[dat.frequency > 0].copy()

    fig, axes = plt.subplots(2, 1, figsize=(17, 13), height_ratios=(1.05, .95))
    pb, ax = axes
    offsets = {"Replicate 1": -.22, "Replicate 2": 0, "Mean": .22}
    for ti, tissue in enumerate(TISSUES[:-1]):
        for series in ("Replicate 1", "Replicate 2", "Mean"):
            vals = dat[(dat.tissue == tissue) & (dat.series == series)].frequency.to_numpy()
            x = ti + offsets[series] + deterministic_jitter(len(vals))
            ax.scatter(x, vals, s=23, color=REP_COLORS[series], marker=MARKERS[series],
                       alpha=.56, edgecolor="white", linewidth=.25)
            if len(vals):
                med = np.median(vals)
                ax.plot([ti + offsets[series] - .075, ti + offsets[series] + .075],
                        [med, med], color="#111111", linewidth=2.0)
    ax.set_xticks(range(len(TISSUES) - 1), [{"CPPdofS":"CPP D30","CPP":"CPP D51"}.get(t,t) for t in TISSUES[:-1]])
    ax.set_yscale("log")
    ax.set_ylabel("IGHV frequency within sample (%) — log scale", fontweight="bold")
    ax.set_title("Non-PBMC tissues: replicate 1, replicate 2, and paired mean",
                 fontweight="bold", fontsize=14)
    ax.grid(axis="y", alpha=.18); ax.set_axisbelow(True)
    rep_legend = [Line2D([], [], marker=MARKERS[s], linestyle="none", markersize=8,
                         markerfacecolor=REP_COLORS[s], markeredgecolor="none", label=s)
                  for s in ("Replicate 1", "Replicate 2", "Mean")]
    ax.legend(handles=rep_legend, frameon=False, ncol=3, loc="upper right")

    pbmc = dat[dat.tissue == "PBMC"]
    days = [d for d in DAY_COLORS if d in set(pbmc.day)]
    day_positions = {d: i for i, d in enumerate(days)}
    for day in days:
        center = day_positions[day]
        for series in ("Replicate 1", "Replicate 2", "Mean"):
            vals = pbmc[(pbmc.day == day) & (pbmc.series == series)].frequency.to_numpy()
            x = center + offsets[series] + deterministic_jitter(len(vals))
            color = REP_COLORS["Mean"] if series == "Mean" else DAY_COLORS[day]
            pb.scatter(x, vals, s=28, color=color, marker=MARKERS[series], alpha=.62,
                       edgecolor="white", linewidth=.3)
            if len(vals):
                med = np.median(vals)
                pb.plot([center + offsets[series] - .075, center + offsets[series] + .075],
                        [med, med], color="#111111", linewidth=2.0)
    pb.set_xticks(range(len(days)), days)
    pb.set_yscale("log")
    pb.set_xlabel("PBMC day", fontweight="bold")
    pb.set_ylabel("IGHV frequency within sample (%) — log scale", fontweight="bold")
    pb.set_title("PBMC: replicates colored by day; marker shape identifies replicate or mean",
                 fontweight="bold", fontsize=14)
    pb.grid(axis="y", alpha=.18); pb.set_axisbelow(True)
    day_legend = [Line2D([], [], marker="o", linestyle="none", markersize=8,
                         markerfacecolor=DAY_COLORS[d], markeredgecolor="none", label=d)
                  for d in days]
    shape_legend = [Line2D([], [], marker=MARKERS[s], linestyle="none", markersize=8,
                           markerfacecolor="#777777" if s != "Mean" else REP_COLORS["Mean"],
                           markeredgecolor="none", label=s)
                    for s in ("Replicate 1", "Replicate 2", "Mean")]
    first = pb.legend(handles=day_legend, frameon=False, ncol=len(days), loc="upper left",
                      title="PBMC day color")
    pb.add_artist(first)
    pb.legend(handles=shape_legend, frameon=False, ncol=3, loc="upper right",
              title="Series marker")

    fig.suptitle("IGHV frequencies within tissues: explicit replicate comparison",
                 fontsize=18, fontweight="bold", y=.995)
    fig.text(.5, .012,
             "Points are IGHV feature frequencies from matched animal–tissue–day samples; black bars show medians. Mean = (replicate 1 + replicate 2) / 2.",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0, .03, 1, .975), h_pad=2.0)
    fig.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Created {OUTPUT.name}; original figure was not modified.")


if __name__ == "__main__":
    main()
