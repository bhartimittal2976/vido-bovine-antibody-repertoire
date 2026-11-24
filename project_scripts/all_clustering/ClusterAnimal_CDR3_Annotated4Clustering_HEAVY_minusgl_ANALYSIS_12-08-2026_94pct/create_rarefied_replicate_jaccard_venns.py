#!/usr/bin/env python3
"""Create independently depth-matched replicate Venns annotated with Jaccard similarity."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2

import create_rarefied_animal_sample_replicate_venns as source


OUT = Path("/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct/cluster_sharing_venn/animal_sample_replicate_venn_rarefied_jaccard")


def calculate(reads, animal, tissue, day, sample_index):
    arr_a = reads[(animal, tissue, day, "a")]
    arr_b = reads[(animal, tissue, day, "b")]
    depth = min(len(arr_a), len(arr_b))
    seed_a = source.BASE_SEED + int(animal) * 1000 + sample_index * 10
    seed_b = seed_a + 1
    counts_a = source.rarefied_cluster_counts(arr_a, depth, seed_a)
    counts_b = source.rarefied_cluster_counts(arr_b, depth, seed_b)
    set_a, set_b = set(counts_a), set(counts_b)
    a_only = len(set_a - set_b)
    b_only = len(set_b - set_a)
    intersection = len(set_a & set_b)
    union = len(set_a | set_b)
    jaccard = intersection / union if union else 0.0
    return (animal, tissue, day, len(arr_a), len(arr_b), depth, seed_a, seed_b,
            len(set_a), len(set_b), a_only, b_only, intersection, union, jaccard,
            100.0 * jaccard)


def draw(ax, row):
    animal, tissue, day = row[:3]
    a_only, b_only, intersection = row[10:13]
    jaccard_percent = row[15]
    venn = venn2(subsets=(a_only, b_only, intersection), set_labels=("", ""),
                 set_colors=source.COLORS, alpha=0.68, ax=ax)
    for region, value in (("10", a_only), ("01", b_only), ("11", intersection)):
        label = venn.get_label_by_id(region)
        if label:
            label.set_text(f"{value:,}")
            label.set_fontsize(12)
            label.set_fontweight("bold")
    ax.set_title({"CPP": "CPP D51", "CPPdofS": "CPP D30"}.get(tissue, f"{tissue} {day}"), fontsize=12, fontweight="bold", pad=5)
    ax.text(0.5, 0.055, f"Jaccard similarity = {jaccard_percent:.2f}%",
            transform=ax.transAxes, ha="center", va="center", fontsize=11,
            fontweight="bold")


def write_tables(rows):
    columns = ["animal", "tissue", "timepoint", "replicate_a_original_reads",
               "replicate_b_original_reads", "rarefaction_depth_reads", "seed_a", "seed_b",
               "replicate_a_clusters_after_rarefaction", "replicate_b_clusters_after_rarefaction",
               "replicate_a_unique_clusters", "replicate_b_unique_clusters", "intersection_clusters",
               "union_clusters", "jaccard_similarity", "jaccard_similarity_percent"]
    with (OUT / "rarefied_replicate_jaccard_similarity.txt").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(rows)
    with (OUT / "rarefaction_normalization_and_jaccard_factors.txt").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["animal", "tissue", "timepoint", "replicate_a_original_reads",
                         "replicate_b_original_reads", "rarefaction_depth_reads", "sampling",
                         "base_seed", "seed_a", "seed_b", "presence_rule", "jaccard_formula"])
        for row in rows:
            writer.writerow([row[0], row[1], row[2], row[3], row[4], row[5],
                             "without replacement", source.BASE_SEED, row[6], row[7],
                             "cluster count after rarefaction > 0",
                             "intersection_clusters / union_clusters"])


def main():
    clusters, reads = source.collect_reads()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for animal in source.ANIMALS:
        fig, axes = plt.subplots(4, 3, figsize=(16, 19))
        axes = list(axes.flat)
        for sample_index, (ax, (tissue, day)) in enumerate(zip(axes, source.SAMPLES)):
            row = calculate(reads, animal, tissue, day, sample_index)
            rows.append(row)
            draw(ax, row)
            one, one_ax = plt.subplots(figsize=(8.5, 7.2))
            draw(one_ax, row)
            one.suptitle(f"Animal {animal}: Clone sharing between replicates",
                         fontsize=16, fontweight="bold")
            one.tight_layout(rect=(0, 0, 1, 0.95))
            one.savefig(OUT / f"Animal_{animal}_{tissue}_{day}_rarefied_replicate_jaccard_venn.png",
                        dpi=300, bbox_inches="tight")
            plt.close(one)
        for ax in axes[len(source.SAMPLES):]:
            ax.axis("off")
        fig.suptitle(f"Animal {animal}: Clone sharing between replicates — Jaccard similarity",
                     fontsize=18, fontweight="bold", y=0.995)
        fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=1.8)
        fig.savefig(OUT / f"Animal_{animal}_all_samples_rarefied_replicate_jaccard_venn_grid.png",
                    dpi=300, bbox_inches="tight")
        plt.close(fig)
    write_tables(rows)
    print(f"Scanned {clusters:,} clusters; wrote {len(rows)} Venns, 3 grids, and 2 TSV files to {OUT}")


if __name__ == "__main__":
    main()
