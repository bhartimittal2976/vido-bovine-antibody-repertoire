#!/usr/bin/env python3
"""Create missing animal-faceted pooled-IGHV tissue comparisons."""
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).absolute().parent
COUNTS = HERE / "pooled_ighv_counts_by_animal_tissue_timepoint.csv"
TOP = HERE / "top10_pooled_IGHV_genes.txt"
ANIMALS = ("47", "48", "49")
D51_TISSUES = ("CPP", "DPP1", "DPP2", "ILN", "JLN", "PBMC")
GENE_COLORS = ("#08306B", "#2171B5", "#4292C6", "#6BAED6", "#9ECAE1",
               "#F28E2B", "#59A14F", "#E15759", "#B279A2", "#76B7B2")
GROUP_COLORS = ("#4C78A8", "#F28E2B", "#59A14F", "#E15759",
                "#B279A2", "#76B7B2", "#EDC948")


COMPARISONS = (
    ("CPP_vs_DPP1", "CPP versus DPP1", ("CPP", "DPP1")),
    ("CPP_vs_DPP2", "CPP versus DPP2", ("CPP", "DPP2")),
    ("DPP1_vs_DPP2", "DPP1 versus DPP2", ("DPP1", "DPP2")),
    ("CPP_vs_DPP_pooled", "CPP versus pooled DPP1+DPP2", ("CPP", "DPP pooled")),
    ("CPP_vs_CPPdofS", "CPP D51 versus CPPdofS D30", ("CPP", "CPPdofS")),
    ("ILN_vs_JLN", "ILN versus JLN at D51", ("ILN", "JLN")),
    ("D51_tissues", "D51 tissue comparison", D51_TISSUES),
)


def top_genes():
    return pd.read_csv(TOP, sep="\t").Pooled_IGHV_gene.astype(str).tolist()


def counter_for(df, animal, group):
    sub = df[df.animal.astype(str) == animal]
    tissues = ["DPP1", "DPP2"] if group == "DPP pooled" else [group]
    sub = sub[sub.tissue.isin(tissues)]
    if group in D51_TISSUES:
        sub = sub[sub.timepoint == "D51"]
    sums = sub.groupby("pooled_ighv_gene").raw_count.sum()
    return Counter(sums.to_dict())


def composition(counter, genes):
    total = sum(counter.values())
    values = np.array([100 * counter[g] / total if total else 0 for g in genes])
    return values


def grouped_by_animal(df, genes, slug, title, groups):
    if slug == "CPP_vs_CPPdofS":
        groups = ("CPPdofS", "CPP")
        title = "CPP D30 versus CPP D51"
    display = {"CPPdofS": "CPP D30", "CPP": "CPP D51"} if slug == "CPP_vs_CPPdofS" else {}
    fig, axes = plt.subplots(1, 3, figsize=(22, 7.5), sharey=True)
    x = np.arange(len(genes)); width = min(.82 / len(groups), .34)
    start = -(len(groups) - 1) * width / 2
    for ax, animal in zip(axes, ANIMALS):
        for i, group in enumerate(groups):
            values = composition(counter_for(df, animal, group), genes)
            ax.bar(x + start + i * width, values, width, label=display.get(group, group),
                   color=GROUP_COLORS[i], edgecolor="white", linewidth=.35)
        ax.set_xticks(x, genes, rotation=65, ha="right", fontsize=8, fontweight="bold")
        ax.set_title(f"Animal {animal}", fontweight="bold", fontsize=13)
        ax.grid(axis="y", alpha=.20); ax.set_axisbelow(True)
    axes[0].set_ylabel("Frequency within animal-group (%)", fontweight="bold")
    axes[-1].legend(frameon=False, fontsize=9)
    fig.suptitle(f"Pooled IGHV top-10 usage by animal: {title}",
                 fontsize=17, fontweight="bold", y=.985)
    fig.text(.5, .935, "Replicates pooled; every animal-group independently normalized",
             ha="center", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, 1, .90), w_pad=1.5)
    fig.savefig(HERE / f"pooled_IGHV_top10_{slug}_by_animal.png",
                dpi=300, bbox_inches="tight")
    plt.close(fig)


def stacked_by_animal(df, genes, slug, title, groups):
    if slug == "CPP_vs_CPPdofS":
        groups = ("CPPdofS", "CPP")
        title = "CPP D30 versus CPP D51"
    display = {"CPPdofS": "CPP D30", "CPP": "CPP D51"} if slug == "CPP_vs_CPPdofS" else {}
    categories = genes + ["Other"]
    palette = list(GENE_COLORS) + ["#BDBDBD"]
    fig, axes = plt.subplots(1, 3, figsize=(22, max(6.3, 1.0 * len(groups) + 3.8)),
                             sharex=True)
    y = np.arange(len(groups))
    for ax, animal in zip(axes, ANIMALS):
        matrix = []
        for group in groups:
            row = composition(counter_for(df, animal, group), genes).tolist()
            row.append(max(0, 100 - sum(row)))
            matrix.append(row)
        matrix = np.asarray(matrix); left = np.zeros(len(groups))
        for j, category in enumerate(categories):
            bars = ax.barh(y, matrix[:, j], left=left, color=palette[j],
                           label=category, edgecolor="white", linewidth=.3)
            for i, bar in enumerate(bars):
                value = matrix[i, j]
                if value >= 5:
                    ax.text(left[i] + value / 2, bar.get_y() + bar.get_height() / 2,
                            f"{value:.1f}%", ha="center", va="center", fontsize=7,
                            fontweight="bold", color="white" if j < 5 else "black")
            left += matrix[:, j]
        ax.set_yticks(y, [display.get(g, g) for g in groups], fontweight="bold"); ax.invert_yaxis()
        ax.set_xlim(0, 100); ax.set_xlabel("Frequency (%)", fontweight="bold")
        ax.set_title(f"Animal {animal}", fontweight="bold", fontsize=13)
        ax.grid(axis="x", alpha=.18); ax.set_axisbelow(True)
    axes[-1].legend(title="Pooled IGHV gene", bbox_to_anchor=(1.01, 1),
                    loc="upper left", frameon=False, fontsize=8)
    fig.suptitle(f"Pooled IGHV composition by animal: {title}",
                 fontsize=17, fontweight="bold", y=.985)
    fig.text(.5, .935, "Top 10 pooled genes plus Other; each animal-group normalized to 100%",
             ha="center", fontsize=9.5)
    fig.tight_layout(rect=(0, 0, .90, .90), w_pad=1.8)
    fig.savefig(HERE / f"pooled_IGHV_top10_{slug}_by_animal_stacked.png",
                dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    df = pd.read_csv(COUNTS, dtype={"animal": str})
    genes = top_genes()
    for slug, title, groups in COMPARISONS:
        grouped_by_animal(df, genes, slug, title, groups)
        stacked_by_animal(df, genes, slug, title, groups)
    print(f"Created {2 * len(COMPARISONS)} missing animal-comparison figures."
          " Existing plots were not modified; PBMC animal-day plots already existed.")


if __name__ == "__main__":
    main()
