#!/usr/bin/env python3
"""Replot the original IGHV pairwise metrics with points colored by animal."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd


HERE = Path(__file__).absolute().parent
INPUT = HERE / "IGHV_within_tissue_metrics.csv"
OUTPUT = HERE / "IGHV_within_tissue_replicate_summary_colored_by_animal.png"
TISSUES = ("PBMC", "CPPdofS", "CPP", "DPP1", "DPP2", "ILN", "JLN")
ANIMAL_COLORS = {"47": "#0072B2", "48": "#E69F00", "49": "#009E73"}


def main():
    df = pd.read_csv(INPUT, dtype={"animal": str})
    fig, axes = plt.subplots(1, 2, figsize=(22, 9))
    panels = (("js_distance", "Jensen–Shannon distance"),
              ("mae_pp", "Mean absolute difference (percentage points)"))

    for ax, (column, ylabel) in zip(axes, panels):
        for tissue_index, tissue in enumerate(TISSUES):
            tissue_rows = df[df.tissue == tissue].sort_values(["animal", "day"])
            animals = tissue_rows.animal.astype(str).tolist()
            values = tissue_rows[column].to_numpy(float)
            # Deterministic spreading makes the 15 PBMC observations visible.
            x = tissue_index + (np.linspace(-.12, .12, len(values)) if len(values) > 1 else 0)
            for xx, yy, animal in zip(np.atleast_1d(x), values, animals):
                ax.scatter(xx, yy, s=72, color=ANIMAL_COLORS[animal], alpha=.86,
                           edgecolor="white", linewidth=.55, zorder=3)
            if len(values):
                median = np.median(values)
                ax.plot([tissue_index - .17, tissue_index + .17], [median, median],
                        color="#222222", linewidth=2.6, zorder=4)
        ax.set_xticks(range(len(TISSUES)), [{"CPPdofS":"IPP D30","CPP":"IPP D51","DPP1":"JPP1","DPP2":"JPP2"}.get(t,t) for t in TISSUES], rotation=35, ha="right")
        ax.set_ylabel(ylabel, fontweight="bold")
        ax.grid(axis="y", alpha=.18)
        ax.set_axisbelow(True)

    legend = [Line2D([], [], marker="o", linestyle="none", markersize=9,
                     markerfacecolor=color, markeredgecolor="white",
                     label=f"Animal {animal}")
              for animal, color in ANIMAL_COLORS.items()]
    legend.append(Line2D([], [], color="#222222", linewidth=2.6, label="Median"))
    fig.legend(handles=legend, loc="upper center", ncol=4, frameon=False,
               bbox_to_anchor=(.5, .935), fontsize=11)
    fig.suptitle("IGHV: replicate differences summarized within tissues\n"
                 "Points colored by animal",
                 fontweight="bold", fontsize=18, y=.995)
    fig.text(.5, .025,
             "Each point is one matched replicate-a versus replicate-b comparison; PBMC has five days per animal. Black line = median.",
             ha="center", fontsize=10.5)
    from matplotlib.text import Text
    for text in fig.findobj(match=Text):
        text.set_color("black")
        text.set_fontweight("bold")
        text.set_fontsize(15)
    fig._suptitle.set_fontsize(20)
    fig.tight_layout(rect=(0, .075, 1, .86), w_pad=2.5)
    fig.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Created {OUTPUT.name}; original figure was not modified.")


if __name__ == "__main__":
    main()
