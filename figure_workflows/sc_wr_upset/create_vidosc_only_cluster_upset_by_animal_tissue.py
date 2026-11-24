#!/usr/bin/env python3
"""UpSet of clusters containing vidosc, split by animal/tissue without replicates."""

import csv
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).absolute().parent
INPUT = HERE.parent / "clustersizes_ALL_plusSingletons_merged_sc_wr_clus_NewNumbering_scclusters"
SETS = (
    "WR 47 DPP1", "WR 48 DPP1", "WR 49 DPP1",
    "WR 47 CPP", "WR 48 CPP", "WR 49 CPP",
    "sc 47 CPP", "sc 48 CPP", "sc 49 CPP",
    "sc 47 DPP1", "sc 48 DPP1", "sc 49 DPP1",
)
INDEX = {name: index for index, name in enumerate(SETS)}
BULK = re.compile(r"_Animal-(201-47|205-48|204-49)_Timepoint-[^_]+_Replicate-[ab]_Tissue-(CPP|DPP1)_", re.I)
SC = re.compile(r"-(47|48|49)_(cpp|dpp)_vidosc(?:;|$)", re.I)
ANIMAL_MAP = {"201-47": "47", "205-48": "48", "204-49": "49"}
plt.rcParams.update({"font.weight": "bold", "axes.labelweight": "bold",
                     "axes.titleweight": "bold"})


def classify(identifier):
    match = BULK.search(identifier)
    if match:
        animal, tissue = match.groups()
        return f"WR {ANIMAL_MAP[animal]} {tissue.upper()}"
    match = SC.search(identifier)
    if match:
        animal, tissue = match.groups()
        return f"sc {animal} {'CPP' if tissue.lower() == 'cpp' else 'DPP1'}"
    return None


def parse():
    intersections = Counter(); set_counts = Counter()
    cluster_count = member_count = unclassified = mismatches = 0
    extracted = HERE / "vidosc_containing_clusters_by_animal_tissue.csv"
    with INPUT.open() as source, extracted.open("w", newline="") as target:
        writer = csv.writer(target)
        writer.writerow(["row_id", "cluster_id", "cluster_size", "number_of_sets",
                         "membership_pattern", *[f"members_{name.replace(' ', '_')}" for name in SETS]])
        for line_number, line in enumerate(source, 1):
            fields = line.split()
            if len(fields) < 4:
                raise ValueError(f"Malformed row {line_number}")
            row_id, cluster_id, stated = fields[:3]
            listed = fields[3:]
            if len(listed) != int(stated): mismatches += 1
            counts = Counter()
            for identifier in listed:
                group = classify(identifier)
                if group is None: unclassified += 1
                else: counts[group] += 1
            sc_present = any(counts[name] for name in SETS if name.startswith("sc "))
            if not sc_present:
                raise ValueError(f"Input row {line_number} contains no vidosc identifier")
            mask = 0
            for name in SETS:
                if counts[name]:
                    mask |= 1 << INDEX[name]; set_counts[name] += 1
            intersections[mask] += 1
            present = [name for name in SETS if counts[name]]
            writer.writerow([row_id, cluster_id, int(stated), len(present), ";".join(present),
                             *[counts[name] for name in SETS]])
            cluster_count += 1; member_count += len(listed)
    return intersections, set_counts, cluster_count, member_count, unclassified, mismatches


def plot(intersections, set_counts):
    items = sorted(intersections.items(), key=lambda item: (-item[1], item[0]))[:50]
    masks, values = zip(*items); x = np.arange(len(items)); y = np.arange(len(SETS))
    fig = plt.figure(figsize=(23, 12), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, width_ratios=(4.2, 13), height_ratios=(4.4, 5.4))
    ax_size = fig.add_subplot(grid[1, 0]); ax_top = fig.add_subplot(grid[0, 1])
    ax_matrix = fig.add_subplot(grid[1, 1], sharex=ax_top)
    ax_top.bar(x, values, color="#238B45", width=.72)
    ax_top.set_ylabel("Number of vidosc-containing clusters", fontweight="bold")
    ax_top.set_title("Top 50 intersections among clusters containing single-cell sequences\n"
                     "animal and tissue resolved; replicates pooled",
                     fontsize=17, fontweight="bold")
    ax_top.set_xticks([]); ax_top.spines[["top", "right"]].set_visible(False)
    for index, value in enumerate(values):
        ax_top.text(index, value, f"{value:,}", ha="center", va="bottom", rotation=90,
                    fontsize=6.5, fontweight="bold")
    sizes = [set_counts[name] for name in SETS]
    colors = ["#80B1D3"]*6 + ["#B3DE69"]*6
    ax_size.barh(y, sizes, color=colors, height=.65)
    ax_size.set_yticks(y, SETS, fontweight="bold"); ax_size.invert_yaxis()
    ax_size.set_xlabel("vidosc-containing clusters\npresent in set", fontweight="bold")
    for index, value in enumerate(sizes):
        ax_size.text(value, index, f" {value:,}", va="center", fontsize=8, fontweight="bold")
    ax_size.grid(axis="x", alpha=.18); ax_size.set_axisbelow(True)
    ax_size.spines[["top", "right"]].set_visible(False)
    for column, mask in enumerate(masks):
        active = [row for row in y if mask & (1 << row)]
        ax_matrix.scatter([column]*len(SETS), y, s=24, color="#D0D0D0", zorder=1)
        ax_matrix.scatter([column]*len(active), active, s=52, color="#238B45", zorder=3)
        if len(active) > 1:
            ax_matrix.vlines(column, min(active), max(active), color="#238B45", lw=1.5, zorder=2)
    ax_matrix.set_yticks(y, SETS, fontweight="bold"); ax_matrix.invert_yaxis()
    ax_matrix.set_xticks(x, [str(i) for i in range(1, len(items)+1)],
                         fontsize=7, fontweight="bold")
    ax_matrix.set_xlabel("Top intersection rank", fontweight="bold")
    ax_matrix.spines[["top", "right", "bottom"]].set_visible(False)
    fig.savefig(HERE / "vidosc_containing_clusters_upset_by_animal_tissue_top50.png",
                dpi=300, bbox_inches="tight")
    plt.close(fig)
    with (HERE / "vidosc_containing_clusters_upset_by_animal_tissue_top50_intersections.csv").open(
            "w", newline="") as handle:
        writer = csv.writer(handle); writer.writerow(["rank", "cluster_count", "number_of_sets", "sets"])
        for rank, (mask, count) in enumerate(items, 1):
            writer.writerow([rank, count, mask.bit_count(),
                             ";".join(name for name in SETS if mask & (1 << INDEX[name]))])


def main():
    intersections, set_counts, clusters, members, unclassified, mismatches = parse()
    plot(intersections, set_counts)
    with (HERE / "vidosc_containing_cluster_set_summary.csv").open("w", newline="") as handle:
        writer = csv.writer(handle); writer.writerow(["set", "clusters_present"])
        for name in SETS: writer.writerow([name, set_counts[name]])
    (HERE / "README_vidosc_containing_cluster_upset.txt").write_text(
        f"Input: {INPUT.name}\nRetained clusters: {clusters:,}; listed members: {members:,}.\n"
        "Every retained cluster contains at least one vidosc member. The UpSet rows resolve whole "
        "repertoire and vidosc by animals 47/48/49 and CPP/DPP1; replicate identifiers are pooled. "
        "The extracted CSV records exact membership and member counts for all retained clusters. "
        "Intersections count 94%-identity clusters, not reads.\n"
        f"Unclassified identifiers: {unclassified}; size mismatches: {mismatches}.\n")
    print(f"Created vidosc-containing cluster UpSet; retained clusters={clusters:,}")


if __name__ == "__main__":
    main()
