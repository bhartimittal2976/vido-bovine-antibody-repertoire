#!/usr/bin/env python3
"""Plot DPP1 and DPP2 cluster sharing among animals from saved intersections."""
import csv
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn3_unweighted


HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'dpp_animal_tissue_cluster_intersections_no_replicates.csv'
ANIMALS = ('47', '48', '49')
ORDER = ('100', '010', '110', '001', '101', '011', '111')
COLORS = ('#1F77B4', '#F28E2B', '#59A14F')


def load_regions(tissue):
    regions = Counter()
    columns = tuple(f'Animal {animal} {tissue}' for animal in ANIMALS)
    with SOURCE.open(newline='') as handle:
        reader = csv.DictReader(handle)
        assert all(column in reader.fieldnames for column in columns)
        for row in reader:
            mask = ''.join(row[column] for column in columns)
            assert set(mask) <= {'0', '1'}
            if mask != '000':
                regions[mask] += int(row['intersection_size'])
    assert all(regions[mask] > 0 for mask in ORDER)
    return regions


def plot(tissue):
    regions = load_regions(tissue)
    total = sum(regions.values())
    animal_totals = [sum(n for mask, n in regions.items() if mask[i] == '1')
                     for i in range(3)]
    shared = sum(n for mask, n in regions.items() if mask.count('1') >= 2)

    fig, ax = plt.subplots(figsize=(14, 14))
    venn = venn3_unweighted(
        subsets=tuple(regions[mask] for mask in ORDER),
        set_labels=tuple(f'Animal {animal}\n{count:,} clusters'
                         for animal, count in zip(ANIMALS, animal_totals)),
        set_colors=COLORS, alpha=.55, ax=ax,
    )
    for mask in ORDER:
        count = regions[mask]
        percent = 100 * count / total
        label = venn.get_label_by_id(mask)
        if label:
            displayed = f'{percent:.2f}%' if percent >= .01 else '<0.01%'
            label.set_text(f'{count:,}\n({displayed})')
            label.set_fontsize(23)
            label.set_fontweight('bold')

    ax.set_title(tissue,
                 fontsize=23, fontweight='bold', pad=24)
    fig.text(.5, .09,
             f'{total:,} distinct {tissue} clusters, including singletons\nReplicates pooled; '
             f'Shared by ≥2 animals: {shared:,} ({100 * shared / total:.2f}%)',
             ha='center', va='bottom', fontsize=23)
    fig.text(.5, .015,
             f'Region percentages use all distinct {tissue} clusters as the denominator.\nCircle areas are schematic.',
             ha='center', va='bottom', fontsize=23)
    fig.subplots_adjust(bottom=.22, top=.93)
    from matplotlib.text import Text
    fig.canvas.draw()
    for label in fig.findobj(match=Text):
        label.set_fontsize(23)
        label.set_fontweight('bold')
    fig.canvas.draw()
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold'
               for t in fig.findobj(match=Text) if t.get_text())
    output = HERE / f'{tissue.lower()}_three_animal_cluster_sharing_venn.png'
    import shutil
    backup = output.with_name(output.stem+'_before_font23.png')
    if output.exists() and not backup.exists(): shutil.copy2(output, backup)
    fig.savefig(output, dpi=300, bbox_inches='tight')
    fig.savefig(output.with_suffix('.pdf'), bbox_inches='tight')
    plt.close(fig)
    print(f'{output.name}: {total:,} clusters; {shared:,} shared ({100 * shared / total:.2f}%)')


if __name__ == '__main__':
    for tissue in ('DPP1', 'DPP2'):
        plot(tissue)
