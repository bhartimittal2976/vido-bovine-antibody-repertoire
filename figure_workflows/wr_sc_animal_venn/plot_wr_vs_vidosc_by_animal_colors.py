#!/usr/bin/env python3
"""Color the WR versus vidosc Venn comparisons by animal using saved counts."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn2_unweighted


HERE = Path(__file__).resolve().parent
COUNTS = HERE / 'sc_vs_whole_repertoire_venn_counts.csv'
ANIMALS = ('47', '48', '49')
PALETTES = {
    '47': ('#4A90C3', '#C9E1EF'),
    '48': ('#F3A45A', '#FCE1C3'),
    '49': ('#74B66C', '#D1EBCB'),
}
TITLE_COLORS = {'47': '#2E76A8', '48': '#D97722', '49': '#4B9345'}


def draw(ax, animal, row):
    subsets = tuple(int(row[column]) for column in
                    ('WR_only_clusters', 'vidosc_only_clusters', 'shared_clusters'))
    total = sum(subsets)
    assert total > 0
    diagram = venn2_unweighted(subsets=subsets,
                               set_labels=('Whole repertoire', 'Single cell (vidosc)'),
                               set_colors=PALETTES[animal], alpha=.8, ax=ax)
    for patch in diagram.patches:
        if patch is not None:
            patch.set_edgecolor('#666666')
            patch.set_linewidth(1.2)
    for region_id, count in zip(('10', '01', '11'), subsets):
        label = diagram.get_label_by_id(region_id)
        if label is not None:
            label.set_text(f'{count:,}\n({100 * count / total:.2f}%)')
            label.set_fontweight('bold')
            label.set_fontsize(9)
    for label in diagram.set_labels or []:
        if label is not None:
            label.set_fontweight('bold')
            label.set_fontsize(10)
    ax.set_title(f'Animal {animal} — CPP + DPP1', color=TITLE_COLORS[animal],
                 fontsize=13, fontweight='bold', pad=12)


def main():
    with COUNTS.open(newline='') as handle:
        rows = {row['comparison']: row for row in csv.DictReader(handle)}
    animal_rows = {animal: rows[f'Animal {animal} | both tissues'] for animal in ANIMALS}

    fig, axes = plt.subplots(1, 3, figsize=(17, 5.8))
    for ax, animal in zip(axes, ANIMALS):
        draw(ax, animal, animal_rows[animal])
    fig.suptitle('CDRH3 cluster sharing by animal', fontsize=17, fontweight='bold')
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(HERE / 'WR_vs_vidosc_Venn_by_animal_both_tissues.png',
                dpi=300, bbox_inches='tight')
    plt.close(fig)

    for animal in ANIMALS:
        fig, ax = plt.subplots(figsize=(8, 6.5))
        draw(ax, animal, animal_rows[animal])
        fig.tight_layout()
        fig.savefig(HERE / f'Animal_{animal}_WR_vs_vidosc_Venn_both_tissues.png',
                    dpi=300, bbox_inches='tight')
        plt.close(fig)
    print('Updated the three-panel animal plot and created three standalone animal plots.')


if __name__ == '__main__':
    main()
