#!/usr/bin/env python3
"""Create an additional replicate-colored concordance scatter; preserve original."""
from pathlib import Path
import math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
from scipy.stats import spearmanr


HERE = Path(__file__).absolute().parent
FREQ = HERE / "replicate_feature_frequencies.csv"
TOTALS = HERE / "sample_sequence_totals.csv"
OUTPUT = HERE / "01_replicate_frequency_scatter_replicates_colored.png"
ANIMALS = ("47", "48", "49")
SPECS = (("ighv", "IGHV genes"), ("isotype", "Isotypes"),
         ("length", "CDRH3 lengths"), ("iso_length", "Isotype–CDRH3 lengths"))
REP_COLORS = {"a": "#0072B2", "b": "#E69F00"}


def aggregated_vectors(freq, totals, analysis, animal):
    sub = freq[(freq.analysis == analysis) & (freq.animal.astype(str) == animal)].copy()
    total_sub = totals[totals.animal.astype(str) == animal].copy()
    weights = {(r.tissue, r.day, r.replicate): r.sequence_count for r in total_sub.itertuples()}
    for rep in ("a", "b"):
        col = f"rep_{rep}_frequency_pct"
        sub[f"weighted_{rep}"] = [value * weights.get((tissue, day, rep), 0) / 100
                                   for value, tissue, day in zip(sub[col], sub.tissue, sub.day)]
    agg = sub.groupby("feature", sort=True)[["weighted_a", "weighted_b"]].sum()
    p = agg.weighted_a.to_numpy(float)
    q = agg.weighted_b.to_numpy(float)
    p = p / p.sum() if p.sum() else p
    q = q / q.sum() if q.sum() else q
    return p, q


def metrics(p, q):
    rho = spearmanr(p, q).statistic if len(p) > 1 and np.std(p) and np.std(q) else np.nan
    mean = (p + q) / 2
    pa, qb = p > 0, q > 0
    js = .5 * np.sum(p[pa] * np.log2(p[pa] / mean[pa]))
    js += .5 * np.sum(q[qb] * np.log2(q[qb] / mean[qb]))
    return rho, math.sqrt(js)


def split_markers(ax, x, y):
    # Two overlaid semicircles preserve each paired (a,b) point while showing both replicates.
    ax.plot(x, y, linestyle="none", marker="o", markersize=5.2,
            markerfacecolor=REP_COLORS["a"], markeredgecolor="white",
            markeredgewidth=.35, fillstyle="left", alpha=.82, zorder=3)
    ax.plot(x, y, linestyle="none", marker="o", markersize=5.2,
            markerfacecolor=REP_COLORS["b"], markeredgecolor="white",
            markeredgewidth=.35, fillstyle="right", alpha=.82, zorder=3)


def main():
    freq = pd.read_csv(FREQ, dtype={"animal": str})
    totals = pd.read_csv(TOTALS, dtype={"animal": str})
    fig, axes = plt.subplots(3, 4, figsize=(19, 14))
    for i, animal in enumerate(ANIMALS):
        for j, (analysis, label) in enumerate(SPECS):
            ax = axes[i, j]
            p, q = aggregated_vectors(freq, totals, analysis, animal)
            x, y = 100 * p, 100 * q
            rho, js = metrics(p, q)
            limit = max(x.max(initial=0), y.max(initial=0)) * 1.06 or 1
            split_markers(ax, x, y)
            ax.plot([0, limit], [0, limit], "--", color="#555555", linewidth=1.3)
            ax.set(xlim=(0, limit), ylim=(0, limit),
                   xlabel="Replicate a frequency (%)", ylabel="Replicate b frequency (%)")
            ax.set_title(f"Animal {animal}: {label}", fontweight="bold", color="#333333")
            ax.text(.04, .95, f"Spearman r = {rho:.3f}\nJS distance = {js:.3f}",
                    transform=ax.transAxes, va="top", fontsize=8.5)
            ax.grid(alpha=.15)
            ax.set_axisbelow(True)
    legend = [
        Line2D([], [], marker="o", linestyle="none", markersize=8,
               markerfacecolor=REP_COLORS["a"], markeredgecolor="none", label="Replicate a"),
        Line2D([], [], marker="o", linestyle="none", markersize=8,
               markerfacecolor=REP_COLORS["b"], markeredgecolor="none", label="Replicate b"),
    ]
    fig.legend(handles=legend, loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(.5, .966), fontsize=11)
    fig.suptitle("Technical-replicate distribution concordance\n"
                 "Split markers: replicate a (blue) and replicate b (orange)",
                 fontweight="bold", fontsize=19, y=.995)
    from matplotlib.text import Text
    for text in fig.findobj(match=Text):
        text.set_color("black")
        text.set_fontweight("bold")
    fig.tight_layout(rect=(0, 0, 1, .945))
    fig.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Created {OUTPUT.name}; original figure was not modified.")


if __name__ == "__main__":
    main()
