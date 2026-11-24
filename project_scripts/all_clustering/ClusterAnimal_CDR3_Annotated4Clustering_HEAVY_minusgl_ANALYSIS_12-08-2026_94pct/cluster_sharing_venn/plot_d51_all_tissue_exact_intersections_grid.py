#!/usr/bin/env python3
"""Plot every exact nonempty D51 tissue intersection in a multi-panel grid."""

from pathlib import Path

import matplotlib.pyplot as plt
import pandas as pd
from matplotlib.colors import to_hex, to_rgb
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FuncFormatter


HERE = Path(__file__).resolve().parent
INPUT = HERE / "D51_all_tissues_exact_cluster_sharing_combinations.csv"
OUTPUT = HERE / "D51_all_tissues_exact_intersections_all_combinations_grid.png"
PANEL_GROUPS = ((1,), (2,), (3,), (4, 5, 6))
TISSUE_COLORS = {
    "CPP": "#74A9CF",
    "DPP1": "#74C476",
    "DPP2": "#A1D99B",
    "ILN": "#9E9AC8",
    "JLN": "#BCBDDC",
    "PBMC": "#FCAE91",
}


def combination_color(label):
    colors = [to_rgb(TISSUE_COLORS[name]) for name in label.split(" & ")]
    return to_hex(tuple(sum(channel) / len(colors) for channel in zip(*colors)))


def main():
    data = pd.read_csv(INPUT)
    combinations = data[data["number_of_sets"] >= 1].copy()
    union = int(data.loc[data["number_of_sets"] > 0, "cluster_count"].sum())

    fig = plt.figure(figsize=(30, 12))
    outer = GridSpec(1, 3, figure=fig, width_ratios=[1, 1, 1], wspace=0.34)
    left = outer[0, 0].subgridspec(2, 1, height_ratios=[6, 15], hspace=0.28)
    axes = [
        fig.add_subplot(left[0, 0]),
        fig.add_subplot(left[1, 0]),
        fig.add_subplot(outer[0, 1]),
        fig.add_subplot(outer[0, 2]),
    ]

    for ax, selected_degrees in zip(axes, PANEL_GROUPS):
        panel = (
            combinations[combinations["number_of_sets"].isin(selected_degrees)]
            .sort_values("cluster_count", ascending=False)
            .reset_index(drop=True)
        )
        bar_colors = [combination_color(label) for label in panel["exact_combination"]]
        bars = ax.barh(panel.index, panel["cluster_count"], color=bar_colors,
                       edgecolor="#FFFFFF", linewidth=0.5, height=0.72)
        ax.set_yticks(panel.index, [label.replace("CPP", "IPP").replace("DPP", "JPP") for label in panel["exact_combination"]], fontsize=9, fontweight="bold")
        ax.set_ylim(len(panel) - 0.5, -0.5)
        ax.set_xlabel("Clusters in exact intersection", fontsize=11, fontweight="bold")
        ax.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{int(value):,}"))
        ax.grid(axis="x", color="#D9D9D9", linewidth=0.8, alpha=0.8)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)

        maximum = int(panel["cluster_count"].max()) if not panel.empty else 1
        ax.set_xlim(0, maximum * 1.46)
        for bar, count in zip(bars, panel["cluster_count"]):
            ax.text(
                count + maximum * 0.015,
                bar.get_y() + bar.get_height() / 2,
                f"{count:,} ({100 * count / union:.3f}%)",
                va="center",
                fontsize=8,
                fontweight="bold",
            )

    fig.suptitle(
        "D51 exact cluster-sharing combinations across IPP, JPP1, JPP2, ILN, JLN and PBMC\n"
        "All unique and shared intersections grouped by number of tissues",
        fontsize=21,
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=3.0, w_pad=4.0)
    fig.savefig(OUTPUT, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {OUTPUT}")
    print(f"Plotted {len(combinations)} nonempty combinations; union={union:,}")


if __name__ == "__main__":
    main()
