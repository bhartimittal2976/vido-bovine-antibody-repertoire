#!/usr/bin/env python3
"""Compare single-cell CDRH3 lengths and UL fraction between tissues."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / 'Isotye-CDRH3/single_cell_isotype_CDRH3_counts_full_metadata.csv'
OUTPUT = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution_and_UL_fraction_bar.png'
DATA = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution.csv'
TISSUES = ('CPP', 'DPP')
LABELS = {'CPP': 'scCPP', 'DPP': 'scDPP1'}
COLORS = {'CPP': '#C45A9F', 'DPP': '#7A5195'}
UL_START = 40


def main():
    counts = Counter()
    with SOURCE.open(newline='') as handle:
        for row in csv.DictReader(handle):
            counts[(row['tissue'], int(row['cdrh3_length_aa']))] += int(row['raw_count'])
    assert counts and {key[0] for key in counts} == set(TISSUES)
    totals = {tissue: sum(count for (t, _), count in counts.items() if t == tissue)
              for tissue in TISSUES}
    ul = {tissue: sum(count for (t, length), count in counts.items()
                      if t == tissue and length >= UL_START) for tissue in TISSUES}
    assert (totals['CPP'], ul['CPP'], totals['DPP'], ul['DPP']) == (20987, 837, 15790, 190)

    lengths = np.arange(min(length for _, length in counts),
                        max(length for _, length in counts) + 1)
    with DATA.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['tissue', 'cdrh3_length_aa', 'raw_count', 'percent_of_all_tissue_sequences',
                         'is_ul'])
        for tissue in TISSUES:
            for length in lengths:
                count = counts[(tissue, int(length))]
                writer.writerow([LABELS[tissue], int(length), count,
                                 f'{100 * count / totals[tissue]:.8f}', int(length >= UL_START)])

    fig, (ax_dist, ax_ul) = plt.subplots(2, 1, figsize=(15, 9),
                                         gridspec_kw={'height_ratios': [3.2, 1.7]})
    width = .42
    for offset, tissue in ((-width/2, 'CPP'), (width/2, 'DPP')):
        values = [100 * counts[(tissue, int(length))] / totals[tissue] for length in lengths]
        ax_dist.bar(lengths + offset, values, width=width, color=COLORS[tissue],
                    label=LABELS[tissue], alpha=.85)
    ax_dist.axvspan(UL_START - .5, lengths[-1] + .8, color='#F6DCEB', alpha=.45,
                    label='UL ≥40 aa', zorder=0)
    ax_dist.axvline(UL_START - .5, color='#555555', linestyle='--', linewidth=1)
    ax_dist.set_xlim(lengths[0] - 1, lengths[-1] + 1)
    ax_dist.set_xticks(lengths[::5])
    ax_dist.set_ylabel('Frequency within tissue (%)', fontweight='bold')
    ax_dist.set_xlabel('CDRH3 length (aa)', fontweight='bold')
    ax_dist.set_title('CDRH3 length distribution', fontsize=14, fontweight='bold')
    ax_dist.legend(frameon=False, ncol=3)
    ax_dist.grid(axis='y', alpha=.2)
    ax_dist.set_axisbelow(True)
    ax_dist.spines[['top', 'right']].set_visible(False)

    bars = ax_ul.bar([LABELS[t] for t in TISSUES],
                     [100 * ul[t] / totals[t] for t in TISSUES],
                     color=[COLORS[t] for t in TISSUES], width=.55)
    ymax = max(bar.get_height() for bar in bars)
    for bar, tissue in zip(bars, TISSUES):
        ax_ul.text(bar.get_x() + bar.get_width()/2, bar.get_height() + ymax * .035,
                   f'{100 * ul[tissue] / totals[tissue]:.2f}%  ({ul[tissue]:,}/{totals[tissue]:,})',
                   ha='center', va='bottom', fontweight='bold')
    ax_ul.set_ylim(0, ymax * 1.24)
    ax_ul.set_ylabel('UL / all sequences (%)', fontweight='bold')
    ax_ul.set_title('Ultralong fraction (CDRH3 ≥40 aa)', fontsize=14, fontweight='bold')
    ax_ul.grid(axis='y', alpha=.2)
    ax_ul.set_axisbelow(True)
    ax_ul.spines[['top', 'right']].set_visible(False)

    fig.suptitle('Single-cell scCPP versus scDPP1 CDRH3 lengths',
                 fontsize=17, fontweight='bold')
    fig.tight_layout(rect=(0, 0, 1, .95), h_pad=2)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT.name}; UL fractions: scCPP {100*ul["CPP"]/totals["CPP"]:.2f}%, '
          f'scDPP1 {100*ul["DPP"]/totals["DPP"]:.2f}%.')


if __name__ == '__main__':
    main()
