#!/usr/bin/env python3
"""Create a 3x2 animal/tissue CDRH3 length plot stacked by isotype."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'single_cell_isotype_CDRH3_length_frequency_animal_tissue.csv'
OUTPUT = HERE / 'single_cell_isotype_CDRH3_length_by_animal_tissue_stacked_3x2.png'
ANIMALS = ('47', '48', '49')
TISSUES = ('CPP', 'DPP')
ISOTYPES = ('IgA', 'IgG', 'IgM', 'NoIso')
PALETTES = {
    '47': {'IgA': '#4A90C3', 'IgG': '#83B6D8', 'IgM': '#C9E1EF', 'NoIso': '#E8F3F9'},
    '48': {'IgA': '#F3A45A', 'IgG': '#F8C18A', 'IgM': '#FCE1C3', 'NoIso': '#FFF1E3'},
    '49': {'IgA': '#74B66C', 'IgG': '#A3D19C', 'IgM': '#D1EBCB', 'NoIso': '#ECF7E9'},
}
TITLE_COLORS = {'47': '#2E76A8', '48': '#D97722', '49': '#4B9345'}
TISSUE_NAMES = {'CPP': 'scCPP', 'DPP': 'scDPP1'}


def main():
    counts = Counter()
    observed_lengths = set()
    with SOURCE.open(newline='') as handle:
        for row in csv.DictReader(handle):
            key = (row['animal'], row['tissue'], row['isotype'], int(row['cdrh3_length_aa']))
            counts[key] += int(row['raw_count'])
            observed_lengths.add(key[-1])
    assert observed_lengths
    lengths = np.arange(min(observed_lengths), max(observed_lengths) + 1)
    groups = [(animal, tissue) for animal in ANIMALS for tissue in TISSUES]
    totals = {group: sum(number for (animal, tissue, _, _), number in counts.items()
                         if (animal, tissue) == group) for group in groups}
    assert all(totals.values())

    fig, axes = plt.subplots(3, 2, figsize=(12, 13), sharex=True, sharey=True)
    ymax = 0
    for ax, (animal, tissue) in zip(axes.flat, groups):
        bottom = np.zeros(len(lengths))
        for isotype in ISOTYPES:
            values = np.array([100 * counts[(animal, tissue, isotype, int(length))]
                               / totals[(animal, tissue)] for length in lengths])
            ax.bar(lengths, values, bottom=bottom, width=.86,
                   color=PALETTES[animal][isotype], edgecolor='white', linewidth=.18)
            bottom += values
        ymax = max(ymax, float(bottom.max()))
        ax.set_title(f'Animal {animal}, {TISSUE_NAMES[tissue]}',
                     fontsize=11, fontweight='bold', color=TITLE_COLORS[animal])
        ax.grid(axis='y', alpha=.2)
        ax.set_axisbelow(True)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_xlim(lengths[0] - .7, lengths[-1] + .7)
        for label in ax.get_yticklabels():
            label.set_fontweight('bold')
    for ax in axes.flat:
        ax.set_ylim(0, ymax * 1.15)
        ax.set_xticks(lengths[::5], [str(length) for length in lengths[::5]])
        for label in ax.get_xticklabels():
            label.set_fontweight('bold')

    handles = [plt.Rectangle((0, 0), 1, 1, color=PALETTES[animal][isotype])
               for animal in ANIMALS for isotype in ISOTYPES]
    labels = [f'{animal} · {isotype}' for animal in ANIMALS for isotype in ISOTYPES]
    fig.legend(handles, labels, title='Animal · Isotype', loc='center left',
               bbox_to_anchor=(.91, .5), frameon=False, fontsize=8)
    fig.suptitle('Single-cell CDRH3 length distribution stacked by isotype, animal and tissue',
                 fontsize=16, fontweight='bold')
    fig.supxlabel('CDRH3 length (aa)', fontsize=13, fontweight='bold')
    fig.supylabel('Frequency within animal and tissue (%)', fontsize=13, fontweight='bold')
    fig.tight_layout(rect=(.04, .035, .9, .95), h_pad=1.4, w_pad=.8)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT.name}; group totals: {totals}')


if __name__ == '__main__':
    main()
