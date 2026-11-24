#!/usr/bin/env python3
"""Plot the three animal rows of CDRH3 length distributions."""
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
OUTPUT = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution_only_by_animal_tissue.png'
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
    fig, axes = plt.subplots(3, 2, figsize=(16, 12), layout='constrained')
    plt.rcParams.update({'text.color': 'black', 'axes.labelcolor': 'black',
                         'xtick.color': 'black', 'ytick.color': 'black'})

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
            ax.set_title(f'Animal {animal}, {LABELS[tissue]}', fontsize=17,
                         fontweight='bold', color='black')
            ax.set_ylabel('Frequency (%)', fontsize=15, fontweight='bold')
            ax.tick_params(axis='both', labelsize=13, colors='black')
            if row == 2:
                ax.set_xlabel('CDRH3 length (aa)', fontsize=15, fontweight='bold')
            ax.grid(axis='y', alpha=.18)
            ax.set_axisbelow(True)
            ax.spines[['top', 'right']].set_visible(False)

    fig.suptitle('Single-cell CDRH3 lengths by animal and tissue',
                 fontsize=22, fontweight='bold', color='black')
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT.name}')


if __name__ == '__main__':
    main()
