#!/usr/bin/env python3
"""Create a six-set animal-by-tissue UpSet plot with replicates combined."""

import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import shutil
import numpy as np
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import FuncFormatter


HERE = Path(__file__).resolve().parent
INPUT = HERE / "clustersizes_ALL_plusSingletons_CPP_CPPdofS_all_NewNumbering_clean_filtered"
OUTPUT_PNG = HERE / "cpp_cppdofs_animal_tissue_cluster_upset_no_replicates.png"
OUTPUT_CSV = HERE / "cpp_cppdofs_animal_tissue_cluster_intersections_no_replicates.csv"
ANIMALS = ("47", "48", "49")
TISSUES = ("CPPdofS", "CPP")
DISPLAY = {"CPPdofS": "IPP D30", "CPP": "IPP D51"}
SET_NAMES = tuple(f"Animal {animal} {DISPLAY[tissue]}" for animal in ANIMALS for tissue in TISSUES)
TOP_N = 35


def member_set_index(identifier: str) -> int:
    animal_index = next(
        (i for i, animal in enumerate(ANIMALS) if f"_{animal}_Timepoint-" in identifier),
        -1,
    )
    if animal_index < 0:
        raise ValueError(f"Could not identify animal in: {identifier[:160]}")

    if "Tissue-CPPdofS" in identifier:
        tissue_index = TISSUES.index("CPPdofS")
    elif "Tissue-CPP" in identifier:
        tissue_index = TISSUES.index("CPP")
    else:
        raise ValueError(f"Could not identify tissue in: {identifier[:160]}")
    return animal_index * len(TISSUES) + tissue_index


def count_memberships():
    intersections = Counter()
    set_sizes = Counter()
    total_clusters = 0

    with INPUT.open() as handle:
        for line_number, line in enumerate(handle, 1):
            fields = line.split()
            if len(fields) < 4:
                raise ValueError(f"Malformed cluster row {line_number}")

            present = {member_set_index(member) for member in fields[3:]}
            mask = sum(1 << index for index in present)
            intersections[mask] += 1
            for index in present:
                set_sizes[index] += 1
            total_clusters += 1

    return intersections, set_sizes, total_clusters


def write_counts(intersections):
    ordered = sorted(intersections.items(), key=lambda item: (-item[1], item[0]))
    with OUTPUT_CSV.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["rank", "intersection_size", "degree", *SET_NAMES])
        for rank, (mask, count) in enumerate(ordered, 1):
            membership = [int(bool(mask & (1 << i))) for i in range(len(SET_NAMES))]
            writer.writerow([rank, count, sum(membership), *membership])
    return ordered


def create_plot(ordered, set_sizes, total_clusters):
    displayed = ordered[:TOP_N]
    masks = [mask for mask, _ in displayed]
    counts = np.array([count for _, count in displayed])
    x = np.arange(len(displayed))
    y = np.arange(len(SET_NAMES))

    fig = plt.figure(figsize=(38, 15))
    grid = GridSpec(
        2, 3, figure=fig, width_ratios=[5, 7, 26], height_ratios=[7, 5],
        hspace=0.10, wspace=0.04, left=.02, right=.99, bottom=.15, top=.90,
    )
    ax_top = fig.add_subplot(grid[0, 2])
    ax_labels = fig.add_subplot(grid[1, 0])
    ax_sets = fig.add_subplot(grid[1, 1], sharey=ax_labels)
    ax_matrix = fig.add_subplot(grid[1, 2], sharex=ax_top, sharey=ax_sets)

    upset_blue = "#2B6CB0"
    set_bar_blue = "#6BAED6"
    bars = ax_top.bar(x, counts, color=upset_blue, width=0.76)
    for i, value in enumerate(counts):
        inside = value > counts.max()*.15
        ax_top.annotate(f'{value:,}', (i, value),
                        xytext=(0, -16 if inside else 8), textcoords='offset points',
                        ha='center', va='top' if inside else 'bottom', rotation=90,
                        fontsize=23, fontweight='bold', color='white' if inside else 'black')
    ax_top.set_ylabel("Number of clusters", fontsize=23, fontweight="bold")
    ax_top.yaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{int(value):,}"))
    ax_top.grid(axis="y", color="#DDDDDD", linewidth=0.8)
    ax_top.set_axisbelow(True)
    ax_top.tick_params(axis="x", bottom=False, labelbottom=False)
    ax_top.spines[["top", "right"]].set_visible(False)
    ax_top.margins(y=0.10)

    set_values = [set_sizes[i] for i in range(len(SET_NAMES))]
    set_bars = ax_sets.barh(y, set_values, color=set_bar_blue, height=0.65)
    ax_sets.bar_label(
        set_bars, labels=[f"{value:,}" for value in set_values],
        padding=4, fontsize=23, fontweight="bold",
    )
    ax_sets.set_yticks(y, labels=[])
    ax_sets.set_xlabel("Set size (clusters)", fontsize=23, fontweight="bold")
    ax_sets.set_xticks([0, 200_000, 400_000])
    ax_sets.tick_params(axis="x", labelrotation=25)
    ax_sets.xaxis.set_major_formatter(FuncFormatter(lambda value, _: f"{int(value):,}"))
    ax_sets.spines[["top", "left", "right"]].set_visible(False)
    ax_sets.tick_params(axis="y", length=0)
    ax_sets.set_xlim(0, max(set_values)*1.65)

    ax_labels.set_xlim(0, 1)
    ax_labels.set_ylim(len(SET_NAMES) - 0.5, -0.5)
    for row, name in zip(y, SET_NAMES):
        ax_labels.text(0.98, row, name, ha="right", va="center",
                       fontsize=23, fontweight="bold")
    ax_labels.axis("off")

    for row in y:
        if row % 2 == 0:
            ax_matrix.axhspan(row - 0.5, row + 0.5, color="#F3F3F3", zorder=0)
    for column, mask in enumerate(masks):
        included = [row for row in y if mask & (1 << row)]
        ax_matrix.scatter(
            np.full(len(y), column), y, s=38, color="#D7D7D7", zorder=1,
        )
        if len(included) > 1:
            ax_matrix.plot(
                [column, column], [min(included), max(included)],
                color=upset_blue, linewidth=2.2, zorder=2,
            )
        ax_matrix.scatter(
            np.full(len(included), column), included, s=58,
            color=upset_blue, zorder=3,
        )

    ax_matrix.set_ylim(len(SET_NAMES) - 0.5, -0.5)
    ax_matrix.set_yticks(y, labels=[])
    ax_matrix.set_xticks(x, labels=[str(i) for i in range(1, len(displayed) + 1)])
    ax_matrix.set_xlabel("Intersection pattern (ranked by size)", fontsize=23, fontweight="bold")
    ax_matrix.spines[["top", "right", "left"]].set_visible(False)
    ax_matrix.tick_params(axis="y", length=0)

    fig.suptitle(
        "CDRH3 cluster sharing by animal and tissue\n"
        "Animals 47–49; IPP D30 vs IPP D51; replicates combined",
        fontsize=23, fontweight="bold", y=0.98,
    )
    fig.text(
        0.5, 0.01,
        f"Top {len(displayed)} of {len(ordered)} nonzero intersections shown; "
        f"{total_clusters:,} total clusters. Each cluster is counted once per set.",
        ha="center", fontsize=23,
    )
    fig.canvas.draw()
    for label in fig.findobj(match=Text):
        label.set_fontsize(23)
        label.set_fontweight('bold')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    labels = [t for ax in (ax_top, ax_labels, ax_sets, ax_matrix)
              for t in list(ax.texts)+ax.get_xticklabels()+ax.get_yticklabels()
              if t.get_visible() and t.get_text()]
    boxes = [t.get_window_extent(renderer) for t in labels]
    for i, box in enumerate(boxes):
        for j in range(i):
            assert not box.overlaps(boxes[j]), f'Overlap: {labels[i].get_text()}, {labels[j].get_text()}'
    backup = OUTPUT_PNG.with_name(OUTPUT_PNG.stem+'_before_font23.png')
    if not backup.exists():
        shutil.copy2(OUTPUT_PNG, backup)
    fig.savefig(OUTPUT_PNG, dpi=300, bbox_inches="tight")
    fig.savefig(OUTPUT_PNG.with_suffix('.pdf'), bbox_inches="tight")
    plt.close(fig)


def main():
    with OUTPUT_CSV.open() as handle:
        rows = list(csv.DictReader(handle))
    ordered = []
    set_sizes = Counter()
    for row in rows:
        mask = 0
        count = int(row['intersection_size'])
        for i, (animal, tissue) in enumerate((a, t) for a in ANIMALS for t in TISSUES):
            if int(row[f'Animal {animal} {tissue}']):
                mask |= 1 << i
                set_sizes[i] += count
        ordered.append((mask, count))
    ordered.sort(key=lambda item: (-item[1], item[0]))
    create_plot(ordered, set_sizes, sum(c for _, c in ordered))
    print('Updated PNG and PDF with bold 23 pt text; verified labels do not overlap.')


if __name__ == '__main__':
    main()
