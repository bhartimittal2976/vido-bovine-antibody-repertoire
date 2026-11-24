#!/usr/bin/env python3
"""Combine existing rarefied diversity values as six animal-replicate colors."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats


HERE = Path("/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/replicate_comparison/diversity")
INPUT = HERE / "replicate_shannon_simpson_diversity.txt"
ANIMALS = ("47", "48", "49")
SAMPLES = (("PBMC", "D7"), ("PBMC", "D30"), ("PBMC", "D37"),
           ("PBMC", "D44"), ("PBMC", "D51"),
           ("CPPdofS", "D30"), ("CPP", "D51"), ("DPP1", "D51"),
           ("DPP2", "D51"), ("ILN", "D51"), ("JLN", "D51"))

# Replicate A: standard animal color; replicate B: lighter shade of the same hue.
COLORS = {
    ("47", "A"): "#1F77B4", ("47", "B"): "#8FBBD9",
    ("48", "A"): "#F28E2B", ("48", "B"): "#F9C795",
    ("49", "A"): "#59A14F", ("49", "B"): "#ACD0A7",
}
OFFSETS = {
    ("47", "A"): -0.27, ("48", "A"): -0.17, ("49", "A"): -0.07,
    ("47", "B"): 0.07, ("48", "B"): 0.17, ("49", "B"): 0.27,
}


def load_rows():
    with INPUT.open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    return {(row["animal"], row["tissue"], row["timepoint"]): row for row in rows}


def panel(ax, rows, a_column, b_column, ylabel, title):
    x = np.arange(len(SAMPLES))
    for animal in ANIMALS:
        for replicate, column in (("A", a_column), ("B", b_column)):
            values = [float(rows[(animal, tissue, day)][column]) for tissue, day in SAMPLES]
            positions = x + OFFSETS[(animal, replicate)]
            ax.scatter(positions, values, s=68, color=COLORS[(animal, replicate)],
                       edgecolor="#3F3F3F", linewidth=0.55,
                       label=f"Animal {animal} — Replicate {replicate}", zorder=3)
    # Link A and B for the same animal within every sample without obscuring colors.
    all_a = []
    all_b = []
    for sample_index, (tissue, day) in enumerate(SAMPLES):
        sample_a = []
        sample_b = []
        for animal in ANIMALS:
            row = rows[(animal, tissue, day)]
            value_a = float(row[a_column])
            value_b = float(row[b_column])
            sample_a.append(value_a)
            sample_b.append(value_b)
            all_a.append(value_a)
            all_b.append(value_b)
            ax.plot([sample_index + OFFSETS[(animal, "A")],
                     sample_index + OFFSETS[(animal, "B")]],
                    [value_a, value_b],
                    color=COLORS[(animal, "A")], alpha=0.28, linewidth=0.9, zorder=1)
        sample_test = stats.wilcoxon(sample_b, sample_a, alternative="two-sided", method="auto")
        sample_label = "*" if sample_test.pvalue < 0.05 else "ns"
        ax.text(sample_index, 0.975, f"p={sample_test.pvalue:.2f}\n{sample_label}",
                transform=ax.get_xaxis_transform(), ha="center", va="top",
                fontsize=8, fontweight="bold")
    labels = [f"{ {'CPPdofS': 'IPP', 'CPP': 'IPP', 'DPP1': 'JPP1', 'DPP2': 'JPP2'}.get(tissue, tissue)} {day}" for tissue, day in SAMPLES]
    ax.set_xticks(x, labels, rotation=45, ha="right", fontweight="bold")
    ax.set_ylabel(ylabel, fontweight="bold")
    overall = stats.wilcoxon(all_b, all_a, alternative="two-sided", method="auto")
    overall_label = "*" if overall.pvalue < 0.05 else "ns"
    ax.set_title(f"{title} — overall paired Wilcoxon p={overall.pvalue:.3f} ({overall_label}; n=33)",
                 fontsize=14, fontweight="bold")
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)


def main():
    rows = load_rows()
    fig, axes = plt.subplots(2, 1, figsize=(22, 16))
    panel(axes[0], rows, "replicate_a_shannon", "replicate_b_shannon",
          "Shannon diversity (H)", "Shannon diversity")
    panel(axes[1], rows, "replicate_a_simpson_1_minus_D",
          "replicate_b_simpson_1_minus_D", "Simpson diversity (1 − D)",
          "Simpson diversity")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.948),
               ncol=3, frameon=False, fontsize=10)
    fig.suptitle("Exact CDRH3 diversity by animal and replicate",
                 fontsize=18, fontweight="bold", y=0.995)
    fig.text(0.5, 0.971,
             "Existing independently rarefied values; tissue/day p-values compare A vs B across 3 animals",
             ha="center", fontsize=10)
    from matplotlib.text import Text
    for ax in axes:
        low, high = ax.get_ylim()
        ax.set_ylim(low, high + (high - low) * 0.14)
    for text in fig.findobj(match=Text):
        text.set_color("black")
        text.set_fontweight("bold")
        text.set_fontsize(13)
    fig._suptitle.set_fontsize(20)
    fig.tight_layout(rect=(0, 0, 1, 0.89), h_pad=3.5)
    output = HERE / "all_tissues_shannon_simpson_six_animal_replicate_colors_with_statistics.png"
    fig.savefig(output, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Created {output.name} from existing values; no diversity recalculation performed")


if __name__ == "__main__":
    main()
