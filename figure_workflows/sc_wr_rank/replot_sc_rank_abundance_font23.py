#!/usr/bin/env python3
"""Split the combined rank-abundance grid into sc and wr figures."""
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({'mathtext.fontset':'dejavusans','mathtext.default':'bf'})
import numpy as np


OUT = Path(__file__).resolve().parent
sys.path.insert(0, str(OUT.parent.parent))
import analyze_sc_wr_pooled_diversity as core


def draw(platform, pooled, filename, title):
    fig, axes = plt.subplots(1, 2, figsize=(22, 9))
    for ax, tissue in zip(axes, ('CPP', 'DPP1')):
        for animal in core.ANIMALS:
            values = np.sort(np.array(list(pooled[(platform, animal, tissue)].values()),
                                      dtype=float))[::-1]
            ax.plot(np.arange(1, len(values) + 1), values / values.sum(),
                    color=core.ANIMAL_COLORS[animal], linewidth=1.5,
                    label=f'Animal {animal}')
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('Clonotype rank')
        ax.set_ylabel('Relative abundance')
        ax.set_title(core.DISPLAY[(platform, tissue)], fontweight='bold')
        ax.grid(alpha=.15)
        ax.spines[['top', 'right']].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5,.015), ncol=3, frameon=False, prop={'size':23,'weight':'bold'})
    fig.suptitle(title, fontweight='bold', fontsize=23)
    from matplotlib.text import Text
    fig.canvas.draw()
    for text in fig.findobj(match=Text):text.set_fontsize(23);text.set_fontweight('bold')
    fig.tight_layout(rect=(0,.12,1,.94),pad=.8,w_pad=3)
    fig.canvas.draw()
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' for t in fig.findobj(match=Text) if t.get_text())
    import shutil
    output=OUT/filename
    backup=output.with_name(output.stem+'_before_font23.png')
    if not backup.exists():shutil.copy2(output,backup)
    fig.savefig(OUT / filename, dpi=300, bbox_inches='tight')
    fig.savefig((OUT/filename).with_suffix('.pdf'),bbox_inches='tight')
    plt.close(fig)


def main():
    libraries, _ = core.read_fasta()
    pooled = {}
    for platform in core.PLATFORMS:
        for animal in core.ANIMALS:
            for tissue in core.TISSUES:
                counts = Counter()
                for key, values in libraries.items():
                    if key[:3] == (platform, animal, tissue):
                        counts.update(values)
                assert counts
                pooled[(platform, animal, tissue)] = counts
    draw('sc', pooled, 'rank_abundance_curves_sc.png',
         'Single-cell rank-abundance curves: merged technical replicates')
    print('Updated SC rank curves PNG and PDF; all text bold 23 pt.')


if __name__ == '__main__':
    main()
