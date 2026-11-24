#!/usr/bin/env python3
"""Depth-match replicate reads, then calculate 94%-cluster sharing Venns."""
import csv
import re
from array import array
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2
import numpy as np


HERE = Path(__file__).absolute().parent
INPUT = HERE / "clustersizes_ALL_plusSingletons_CDR3_Annotated4Clustering_HEAVY_minusgl_NewNumbering"
OUT = HERE / "cluster_sharing_venn" / "animal_sample_replicate_venn_rarefied"
ANIMALS = ("47", "48", "49")
SAMPLES = (("CPP", "D51"), ("CPPdofS", "D30"), ("DPP1", "D51"),
           ("DPP2", "D51"), ("ILN", "D51"), ("JLN", "D51"),
           ("PBMC", "D7"), ("PBMC", "D30"), ("PBMC", "D37"),
           ("PBMC", "D44"), ("PBMC", "D51"))
COLORS = ("#A6CEE3", "#FDBF9B")
BASE_SEED = 20260825
RX = re.compile(
    r"_Animal-[^_]*_(47|48|49)_Timepoint-(D7|D30|D37|D44|D51)_"
    r"Replicate-([ab])_Tissue-(CPPdofS|CPP|DPP1|DPP2|ILN|JLN|PBMC)_",
    re.I,
)


def collect_reads():
    keys = [(a, t, d, r) for a in ANIMALS for t, d in SAMPLES for r in ("a", "b")]
    reads = {key: array("I") for key in keys}
    clusters = 0
    with INPUT.open(errors="replace") as handle:
        for cluster_id, line in enumerate(handle):
            clusters += 1
            for token in line.split()[3:]:
                match = RX.search(token)
                if not match:
                    continue
                animal, day, replicate, tissue = match.groups()
                tissue = "PBMC" if tissue.upper() == "PBMC" else tissue
                key = (animal, tissue, day.upper(), replicate.lower())
                if key in reads:
                    reads[key].append(cluster_id)
    return clusters, reads


def rarefied_cluster_counts(read_ids, depth, seed):
    values = np.frombuffer(read_ids, dtype=np.uint32)
    if depth == len(values):
        selected = values
    else:
        rng = np.random.default_rng(seed)
        selected = values[rng.choice(len(values), size=depth, replace=False)]
    cluster_ids, cluster_read_counts = np.unique(selected, return_counts=True)
    return Counter(dict(zip(cluster_ids.tolist(), cluster_read_counts.tolist())))


def draw(ax, counts, abundances, animal, tissue, day):
    a_only, b_only, shared = counts
    a_unique_abundance, b_unique_abundance, mean_shared_abundance = abundances
    venn = venn2(subsets=counts, set_labels=("", ""), set_colors=COLORS, alpha=.68, ax=ax)
    labels = {"10": f"{a_only:,}\n({a_unique_abundance:.2f}%)",
              "01": f"{b_only:,}\n({b_unique_abundance:.2f}%)",
              "11": f"{shared:,}\n({mean_shared_abundance:.2f}%)"}
    for region, text in labels.items():
        label = venn.get_label_by_id(region)
        if label:
            label.set_text(text); label.set_fontweight("bold"); label.set_fontsize(10)
    ax.set_title(f"{tissue} {day}", fontweight="bold", fontsize=11)


def analyze(reads):
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for animal in ANIMALS:
        fig, axes = plt.subplots(4, 3, figsize=(16, 19)); axes = list(axes.flat)
        for sample_index, (ax, (tissue, day)) in enumerate(zip(axes, SAMPLES)):
            arr_a = reads[(animal, tissue, day, "a")]
            arr_b = reads[(animal, tissue, day, "b")]
            depth = min(len(arr_a), len(arr_b))
            seed_a = BASE_SEED + int(animal) * 1000 + sample_index * 10
            seed_b = seed_a + 1
            counts_a = rarefied_cluster_counts(arr_a, depth, seed_a)
            counts_b = rarefied_cluster_counts(arr_b, depth, seed_b)
            set_a, set_b = set(counts_a), set(counts_b)
            shared = len(set_a & set_b); a_only = len(set_a - set_b); b_only = len(set_b - set_a)
            union = a_only + b_only + shared
            jaccard = 100 * shared / union if union else 0
            counts = (a_only, b_only, shared)
            shared_ids = set_a & set_b
            a_unique_reads = sum(counts_a[k] for k in set_a - set_b)
            b_unique_reads = sum(counts_b[k] for k in set_b - set_a)
            a_shared_reads = sum(counts_a[k] for k in shared_ids)
            b_shared_reads = sum(counts_b[k] for k in shared_ids)
            a_unique_abundance = 100 * a_unique_reads / depth if depth else 0
            b_unique_abundance = 100 * b_unique_reads / depth if depth else 0
            a_shared_abundance = 100 * a_shared_reads / depth if depth else 0
            b_shared_abundance = 100 * b_shared_reads / depth if depth else 0
            mean_shared_abundance = (a_shared_abundance + b_shared_abundance) / 2
            abundances = (a_unique_abundance, b_unique_abundance, mean_shared_abundance)
            draw(ax, counts, abundances, animal, tissue, day)
            results.append((animal, tissue, day, len(arr_a), len(arr_b), depth,
                            seed_a, seed_b, len(set_a), len(set_b), a_only, b_only,
                            shared, union, jaccard, a_unique_reads, b_unique_reads,
                            a_shared_reads, b_shared_reads, a_unique_abundance,
                            b_unique_abundance, a_shared_abundance, b_shared_abundance,
                            mean_shared_abundance))
            one, one_ax = plt.subplots(figsize=(7.5, 6.5)); draw(one_ax, counts, abundances, animal, tissue, day)
            one.suptitle(f"Animal {animal}: Clone sharing between depth-matched replicates",
                         fontsize=14, fontweight="bold")
            one.tight_layout(rect=(0, 0, 1, .95))
            one.savefig(OUT / f"Animal_{animal}_{tissue}_{day}_rarefied_replicate_cluster_sharing_venn.png",
                        dpi=300, bbox_inches="tight"); plt.close(one)
        for ax in axes[len(SAMPLES):]: ax.axis("off")
        fig.suptitle(f"Animal {animal}: Clone sharing between depth-matched replicates",
                     fontsize=18, fontweight="bold", y=.995)
        fig.tight_layout(rect=(0, 0, 1, .965), h_pad=1.8)
        fig.savefig(OUT / f"Animal_{animal}_all_samples_rarefied_replicate_cluster_sharing_venn_grid.png",
                    dpi=300, bbox_inches="tight"); plt.close(fig)
    return results


def write_tables(rows):
    columns = ["animal", "tissue", "timepoint", "replicate_a_original_reads",
               "replicate_b_original_reads", "rarefaction_depth_reads", "seed_a", "seed_b",
               "replicate_a_clusters_after_rarefaction", "replicate_b_clusters_after_rarefaction",
               "replicate_a_unique_clusters", "replicate_b_unique_clusters", "shared_clusters",
               "union_clusters", "jaccard_shared_cluster_percent",
               "replicate_a_unique_region_reads", "replicate_b_unique_region_reads",
               "replicate_a_shared_region_reads", "replicate_b_shared_region_reads",
               "replicate_a_unique_abundance_percent", "replicate_b_unique_abundance_percent",
               "replicate_a_shared_abundance_percent", "replicate_b_shared_abundance_percent",
               "mean_shared_abundance_percent"]
    with (OUT / "rarefied_replicate_cluster_sharing_counts.csv").open("w", newline="") as handle:
        writer = csv.writer(handle); writer.writerow(columns); writer.writerows(rows)
    with (OUT / "rarefaction_normalization_factors.txt").open("w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["animal", "tissue", "timepoint", "replicate_a_original_reads",
                         "replicate_b_original_reads", "normalization_factor_rarefaction_depth_reads",
                         "sampling", "base_seed", "seed_a", "seed_b",
                         "cluster_frequency_formula", "single_shared_frequency_formula"])
        for row in rows:
            writer.writerow([row[0], row[1], row[2], row[3], row[4], row[5],
                             "without replacement", BASE_SEED, row[6], row[7],
                             "100 * cluster_sequence_count / rarefaction_depth_reads",
                             "mean(replicate_a_shared_abundance_percent,replicate_b_shared_abundance_percent)"])


def main():
    clusters, reads = collect_reads()
    rows = analyze(reads); write_tables(rows)
    print(f"Scanned {clusters:,} clusters; created 33 rarefied Venns and 3 grids in {OUT}")


if __name__ == "__main__":
    main()
