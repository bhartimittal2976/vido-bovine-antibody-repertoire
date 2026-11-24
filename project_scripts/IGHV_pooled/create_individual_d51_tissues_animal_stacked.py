#!/usr/bin/env python3
"""Split the DPP1/DPP2 D51 composition into bold 23 pt animal plots."""
import csv
from collections import Counter
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np

HERE = Path(__file__).resolve().parent
ANIMALS = ('47', '48', '49')
GROUPS = ('CPP', 'DPP1', 'DPP2', 'ILN', 'JLN', 'PBMC')
COLORS = ('#08306B', '#2171B5', '#4292C6', '#6BAED6', '#9ECAE1',
          '#F28E2B', '#59A14F', '#E15759', '#B279A2', '#76B7B2', '#BDBDBD')
plt.rcParams.update({'font.size': 23, 'font.weight': 'bold',
    'axes.labelsize': 23, 'axes.labelweight': 'bold',
    'axes.titlesize': 23, 'axes.titleweight': 'bold',
    'xtick.labelsize': 23, 'ytick.labelsize': 23,
    'legend.fontsize': 23, 'legend.title_fontsize': 23})


def main():
    with (HERE/'top10_pooled_IGHV_genes.txt').open() as handle:
        genes = [r['Pooled_IGHV_gene'] for r in csv.DictReader(handle, delimiter='\t')]
    counts = {(a, g): Counter() for a in ANIMALS for g in GROUPS}
    with (HERE/'pooled_ighv_counts_by_animal_tissue_timepoint.csv').open() as handle:
        for row in csv.DictReader(handle):
            key = (row['animal'], row['tissue'])
            if key in counts and row['timepoint']=='D51':
                counts[key][row['pooled_ighv_gene']] += int(row['raw_count'])
    for animal in ANIMALS:
        matrix = []
        for group in GROUPS:
            counter = counts[(animal, group)]
            total = sum(counter.values())
            assert total > 0
            values = [100*counter[g]/total for g in genes]
            matrix.append(values+[max(0, 100-sum(values))])
        matrix = np.asarray(matrix)
        assert np.allclose(matrix.sum(axis=1), 100)
        fig, ax = plt.subplots(figsize=(20, 13))
        fig.subplots_adjust(left=.12, right=.74, bottom=.12, top=.88)
        y = np.arange(len(GROUPS))
        left = np.zeros(len(GROUPS))
        labels = []
        for j, (gene, color) in enumerate(zip(genes+['Other'], COLORS)):
            bars = ax.barh(y, matrix[:, j], left=left, color=color,
                           label=gene, edgecolor='white', linewidth=.3)
            for i, bar in enumerate(bars):
                value = matrix[i, j]
                if value >= 5:
                    labels.append(ax.text(left[i]+value/2, bar.get_y()+bar.get_height()/2,
                        f'{value:.1f}%', ha='center', va='center',
                        rotation=90 if value < 10 else 0,
                        color='white' if j < 5 else 'black',
                        fontsize=23, fontweight='bold'))
            left += matrix[:, j]
        ax.set_yticks(y, ['IPP', 'JPP1', 'JPP2', 'ILN', 'JLN', 'PBMC'])
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_xticks(np.arange(0, 101, 20))
        ax.set_xlabel('Frequency (%)', labelpad=14)
        ax.set_title(f'Animal {animal}', pad=6)
        fig.suptitle('Pooled IGHV composition | D51 tissue comparison',
                     fontsize=23, fontweight='bold', y=.98)
        ax.grid(axis='x', alpha=.18)
        ax.set_axisbelow(True)
        legend = ax.legend(title='Pooled IGHV gene', bbox_to_anchor=(1.02, 1),
            loc='upper left', frameon=False, prop={'size':23, 'weight':'bold'},
            title_fontsize=23, labelspacing=.55)
        legend.get_title().set_fontweight('bold')
        fig.canvas.draw()
        for t in fig.findobj(match=Text):
            t.set_fontsize(23)
            t.set_fontweight('bold')
        fig.canvas.draw()
        renderer = fig.canvas.get_renderer()
        boxes = [t.get_window_extent(renderer) for t in labels]
        for i, box in enumerate(boxes):
            assert all(not box.overlaps(other) for other in boxes[:i])
        assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold'
                   for t in fig.findobj(match=Text) if t.get_text())
        for ext in ('png', 'pdf'):
            output = HERE/f'pooled_IGHV_top10_D51_tissues_A{animal}_stacked.{ext}'
            fig.savefig(output, dpi=300, bbox_inches='tight')
            print(output.name)
        plt.close(fig)


if __name__ == '__main__':
    main()
