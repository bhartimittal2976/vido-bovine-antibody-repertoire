"""Replot the D51 tissue rarefaction curves from their saved CSV table."""
from collections import defaultdict
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

BASE = Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/replicate_comparison/diversity/D51_tissues_pooled_replicates')
INPUT = BASE / 'D51_tissues_DPP_separate_rarefaction_curves.csv'
OUTPUT = Path('/tmp/D51_tissues_DPP_separate_rarefaction_curves_by_animal.png')
GROUPS = ('CPP', 'DPP1', 'DPP2', 'ILN', 'JLN', 'PBMC')
DISPLAY = {'CPP': 'IPP', 'DPP1': 'JPP1', 'DPP2': 'JPP2'}

def main():
    curves = defaultdict(lambda: ([], []))
    with INPUT.open() as handle:
        for row in csv.DictReader(handle):
            x, y = curves[(row['animal'], row['group'])]
            x.append(int(row['depth'])); y.append(float(row['expected_richness']))
    depth = max(max(x) for x, _ in curves.values())
    fig, axes = plt.subplots(1, 3, figsize=(22, 7))
    colors = plt.get_cmap('tab10').colors
    for ax, animal in zip(axes, ('47', '48', '49')):
        for group, color in zip(GROUPS, colors):
            x, y = curves[(animal, group)]
            ax.plot(x, y, color=color, linewidth=1.8, label=DISPLAY.get(group, group))
        ax.set_title(f'Animal {animal}', fontsize=18, fontweight='bold', color='black')
        ax.set_xlabel('Sequences sampled', fontsize=15, fontweight='bold', color='black')
        ax.set_ylabel('Expected exact CDRH3 richness', fontsize=15, fontweight='bold', color='black')
        ax.grid(alpha=.18)
        ax.legend(frameon=False, prop={'size': 13, 'weight': 'bold'})
        for label in ax.get_xticklabels() + ax.get_yticklabels():
            label.set_fontsize(13); label.set_fontweight('bold'); label.set_color('black')
    fig.suptitle(f'D51 tissues JPP separate | Common depth range: 0–{depth:,} sequences',
                 fontsize=20, fontweight='bold', color='black')
    fig.tight_layout(rect=(0, 0, 1, .92), w_pad=2)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)

if __name__ == '__main__':
    main()
