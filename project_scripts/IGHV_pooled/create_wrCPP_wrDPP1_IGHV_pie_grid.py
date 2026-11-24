#!/usr/bin/env python3
"""Create a whole-repertoire wrCPP/wrDPP1 pooled IGHV pie-chart grid."""
import os
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(os.environ.get("IGHV_POOLED_RESULTS", Path(__file__).parent))
SOURCE = HERE / "pooled_ighv_frequency_D51_tissues.csv"
OUTPUT = HERE / "pooled_IGHV_wrCPP_wrDPP1_pie_grid_top10_plus_Other.png"
TOP10 = ("IGHV1-14", "IGHV1-10", "IGHV1-20", "IGHV1-27", "IGHV1-21",
         "IGHV1-17", "IGHV1-7", "IGHV1-39", "IGHV1-30", "IGHV1-25")

# Same gene-to-color mapping as the scCPP/scDPP1 light pie grid.
SC_ORDER = ("IGHV1-14", "IGHV1-10", "IGHV1-27", "IGHV1-17", "IGHV1-21",
            "IGHV1-20", "IGHV1-7", "IGHV1-30", "IGHV1-39", "IGHV1-25")
SC_COLORS = ("#AFC6E9", "#BDD7EE", "#C9E4F2", "#BFE3DC", "#CFE8C5",
             "#D7D1EA", "#E8C7DC", "#F1C6BE", "#D9C2E9", "#C8C4E8")
COLORS = dict(zip(SC_ORDER, SC_COLORS))
COLORS["Other"] = "#E2E2E2"


def main():
    data = pd.read_csv(SOURCE)
    labels = list(TOP10) + ["Other"]
    display = {"CPP": "wrCPP", "DPP1": "wrDPP1"}
    fig, axes = plt.subplots(1, 2, figsize=(17.5, 7.5))
    legend_wedges = None
    for ax, tissue in zip(axes, ("CPP", "DPP1")):
        subset = data[data.group == tissue].set_index("pooled_ighv_gene")
        values = [float(subset.percent_frequency.get(gene, 0)) for gene in TOP10]
        values.append(max(0, 100-sum(values)))
        wedges, _ = ax.pie(values, colors=[COLORS[label] for label in labels],
                           startangle=90, counterclock=False,
                           wedgeprops={"edgecolor": "white", "linewidth": .8})
        for wedge, value in zip(wedges, values):
            if value < 3:
                continue
            angle = np.deg2rad((wedge.theta1+wedge.theta2)/2)
            x, y = np.cos(angle), np.sin(angle)
            ax.annotate(f"{value:.1f}%", xy=(.98*x, .98*y), xytext=(1.12*x, 1.12*y),
                        ha="left" if x >= 0 else "right", va="center",
                        fontsize=9, fontweight="bold",
                        arrowprops={"arrowstyle": "-", "color": "#666", "lw": .7,
                                    "shrinkA": 0, "shrinkB": 0,
                                    "connectionstyle": "arc3,rad=0"})
        ax.set_title(display[tissue], fontsize=15, fontweight="bold")
        ax.axis("equal")
        legend_wedges = wedges
    fig.suptitle("Whole-repertoire IGHV composition by tissue\n"
                 "(animals and replicates pooled; D51)",
                 fontsize=17, fontweight="bold")
    fig.legend(legend_wedges, labels, title="IGHV gene", loc="center right",
               bbox_to_anchor=(.99, .5), frameon=False,
               prop={"weight": "bold"}, title_fontproperties={"weight": "bold"})
    fig.subplots_adjust(right=.82, top=.84, wspace=.22)
    fig.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Created {OUTPUT}")


if __name__ == "__main__":
    main()
