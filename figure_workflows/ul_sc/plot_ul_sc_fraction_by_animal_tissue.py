#!/usr/bin/env python3
"""Create a standalone version of the ultralong-fraction summary panel."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'ul_sc_CPP_vs_DPP1_length_distribution_by_animal_tissue.csv'
OUTPUT = HERE / 'ul_sc_CPP_vs_DPP1_UL_fraction_bar_by_animal_tissue.png'
ANIMALS = ('47', '48', '49')
TISSUES = ('scCPP', 'scDPP1')
BASE = {'47': '#4A90C3', '48': '#F3A45A', '49': '#74B66C'}
LIGHT = {'47': '#83B6D8', '48': '#F8C18A', '49': '#A3D19C'}


def main():
    totals, ul = Counter(), Counter()
    with SOURCE.open(newline='') as handle:
        for row in csv.DictReader(handle):
            group = (row['animal'], row['tissue'])
            count = int(row['raw_count'])
            totals[group] += count
            if int(row['cdrh3_length_aa']) >= 40:
                ul[group] += count
    groups = [(a, t) for a in ANIMALS for t in TISSUES]
    assert all(totals[g] for g in groups)
    assert sum(totals.values()) == 36777 and sum(ul.values()) == 1027
    values = [100 * ul[g] / totals[g] for g in groups]
    colors = [BASE[a] if t == 'scCPP' else LIGHT[a] for a, t in groups]
    fig, ax = plt.subplots(figsize=(11, 5.5), layout='constrained')
    bars = ax.bar(np.arange(len(groups)), values, color=colors, width=.45)
    maximum = max(values)
    for bar, group, value in zip(bars, groups, values):
        ax.text(bar.get_x() + bar.get_width()/2, value + maximum*.035,
                f'{value:.2f}%',
                ha='center', va='bottom', fontsize=12, fontweight='bold')
    ax.set_xticks(np.arange(len(groups)),
                  [f"Animal {a}\n{t.replace('CPP', 'IPP').replace('DPP', 'JPP')}" for a, t in groups],
                  fontsize=12, fontweight='bold', color='black')
    ax.tick_params(axis='y', labelsize=12)
    ax.set_ylim(0, maximum*1.30)
    ax.set_ylabel('UL %', fontsize=13, fontweight='bold')
    ax.set_title('Ultralong fraction (CDRH3 ≥40 aa)',
                 fontsize=16, fontweight='bold', pad=16, color='black')
    ax.grid(axis='y', alpha=.2)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT}')
    for group, value in zip(groups, values):
        print(f'{group}: {value:.2f}% ({ul[group]}/{totals[group]})')


if __name__ == '__main__':
    main()
