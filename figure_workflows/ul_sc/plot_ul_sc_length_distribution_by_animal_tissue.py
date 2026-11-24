#!/usr/bin/env python3
"""Plot CDRH3 length distributions and ultralong fractions by animal and tissue."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'Isotye-CDRH3/single_cell_isotype_CDRH3_counts_full_metadata.csv'
OUTPUT = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution_and_UL_fraction_bar_by_animal_tissue.png'
DATA = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution_by_animal_tissue.csv'
ANIMALS = ('47', '48', '49')
TISSUES = ('CPP', 'DPP')
LABELS = {'CPP': 'scCPP', 'DPP': 'scDPP1'}
BASE = {'47': '#4A90C3', '48': '#F3A45A', '49': '#74B66C'}
LIGHT = {'47': '#83B6D8', '48': '#F8C18A', '49': '#A3D19C'}
TITLE = {'47': '#2E76A8', '48': '#D97722', '49': '#4B9345'}
UL_START = 40


def main():
    counts = Counter()
    with SOURCE.open(newline='') as handle:
        for row in csv.DictReader(handle):
            animal = row['animal']
            tissue = row['tissue']
            if animal in ANIMALS and tissue in TISSUES:
                counts[(animal, tissue, int(row['cdrh3_length_aa']))] += int(row['raw_count'])

    totals = {(a, t): sum(n for (aa, tt, _), n in counts.items() if aa == a and tt == t)
              for a in ANIMALS for t in TISSUES}
    ul = {(a, t): sum(n for (aa, tt, length), n in counts.items()
                      if aa == a and tt == t and length >= UL_START)
          for a in ANIMALS for t in TISSUES}
    assert all(totals.values()) and sum(totals.values()) == 36777 and sum(ul.values()) == 1027

    lengths = np.arange(min(k[2] for k in counts), max(k[2] for k in counts) + 1)
    with DATA.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['animal', 'tissue', 'cdrh3_length_aa', 'raw_count',
                         'percent_of_animal_tissue_sequences', 'is_ul'])
        for animal in ANIMALS:
            for tissue in TISSUES:
                for length in lengths:
                    n = counts[(animal, tissue, int(length))]
                    writer.writerow([animal, LABELS[tissue], int(length), n,
                                     f'{100*n/totals[(animal,tissue)]:.8f}',
                                     int(length >= UL_START)])

    fig = plt.figure(figsize=(16, 15))
    grid = fig.add_gridspec(4, 2, height_ratios=[1, 1, 1, .9], hspace=.48, wspace=.16)
    axes = np.array([[fig.add_subplot(grid[r, c]) for c in range(2)] for r in range(3)])

    ymax = 0
    for animal in ANIMALS:
        for tissue in TISSUES:
            vals = [100*counts[(animal, tissue, int(x))]/totals[(animal, tissue)] for x in lengths]
            ymax = max(ymax, max(vals))
    for row, animal in enumerate(ANIMALS):
        for col, tissue in enumerate(TISSUES):
            ax = axes[row, col]
            values = [100*counts[(animal, tissue, int(x))]/totals[(animal, tissue)] for x in lengths]
            color = BASE[animal] if tissue == 'CPP' else LIGHT[animal]
            ax.axvspan(UL_START-.5, lengths[-1]+.8, color=color, alpha=.10, zorder=0)
            ax.bar(lengths, values, width=.88, color=color, alpha=.92)
            ax.axvline(UL_START-.5, color='#555555', linestyle='--', linewidth=1)
            ax.set_xlim(lengths[0]-1, lengths[-1]+1)
            ax.set_ylim(0, ymax*1.08)
            ax.set_xticks(lengths[::10])
            ax.set_title(f'Animal {animal}, {LABELS[tissue]}', fontsize=12,
                         fontweight='bold', color=TITLE[animal])
            ax.set_ylabel('Frequency (%)', fontweight='bold')
            if row == 2:
                ax.set_xlabel('CDRH3 length (aa)', fontweight='bold')
            ax.grid(axis='y', alpha=.18)
            ax.set_axisbelow(True)
            ax.spines[['top', 'right']].set_visible(False)

    ax_ul = fig.add_subplot(grid[3, :])
    groups = [(a, t) for a in ANIMALS for t in TISSUES]
    x = np.arange(len(groups))
    values = [100*ul[g]/totals[g] for g in groups]
    colors = [BASE[a] if t == 'CPP' else LIGHT[a] for a, t in groups]
    bars = ax_ul.bar(x, values, color=colors, width=.66)
    maximum = max(values)
    for bar, group, value in zip(bars, groups, values):
        ax_ul.text(bar.get_x()+bar.get_width()/2, value+maximum*.035,
                   f'{value:.2f}%\n({ul[group]:,}/{totals[group]:,})',
                   ha='center', va='bottom', fontsize=9, fontweight='bold')
    labels = [f'Animal {a}\n{LABELS[t]}' for a, t in groups]
    ax_ul.set_xticks(x, labels, fontweight='bold')
    for tick, (animal, _) in zip(ax_ul.get_xticklabels(), groups):
        tick.set_color(TITLE[animal])
    ax_ul.set_ylim(0, maximum*1.30)
    ax_ul.set_ylabel('UL / all sequences (%)', fontweight='bold')
    ax_ul.set_title('Ultralong fraction (CDRH3 ≥40 aa)', fontsize=14, fontweight='bold')
    ax_ul.grid(axis='y', alpha=.2)
    ax_ul.set_axisbelow(True)
    ax_ul.spines[['top', 'right']].set_visible(False)

    handles = []
    legend_labels = []
    for animal in ANIMALS:
        handles.extend([Patch(facecolor=BASE[animal]), Patch(facecolor=LIGHT[animal])])
        legend_labels.extend([f'Animal {animal}, scCPP', f'Animal {animal}, scDPP1'])
    fig.legend(handles, legend_labels, loc='upper right', bbox_to_anchor=(.97, .965),
               frameon=False, ncol=3, fontsize=9)
    fig.suptitle('Single-cell CDRH3 lengths by animal and tissue',
                 fontsize=18, fontweight='bold', y=.992)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT.name}')
    for animal, tissue in groups:
        print(f'Animal {animal} {LABELS[tissue]}: {100*ul[(animal,tissue)]/totals[(animal,tissue)]:.2f}% '
              f'({ul[(animal,tissue)]}/{totals[(animal,tissue)]})')


if __name__ == '__main__':
    main()
