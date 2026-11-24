#!/usr/bin/env python3
"""Replot CPP rank curves from saved data with consistent bold 23 pt text."""
import csv
import gzip
import shutil
from collections import defaultdict
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np

HERE = Path(__file__).resolve().parent
COLORS = {'47':'#1F77B4', '48':'#F28E2B', '49':'#59A14F'}
GROUPS = ('CPPdofS D30', 'CPP D51')
plt.rcParams.update({'font.size':23, 'font.weight':'bold',
    'axes.labelsize':23, 'axes.labelweight':'bold',
    'axes.titlesize':23, 'axes.titleweight':'bold',
    'xtick.labelsize':23, 'ytick.labelsize':23,
    'legend.fontsize':23, 'figure.titlesize':23,
    'mathtext.fontset':'dejavusans', 'mathtext.default':'bf'})


def main():
    data = defaultdict(lambda: ([], []))
    with gzip.open(HERE/'CPP_vs_CPPdofS_rank_abundance.csv.gz', 'rt') as handle:
        for row in csv.DictReader(handle):
            x, y = data[(row['animal'], row['group'])]
            x.append(int(row['rank']))
            y.append(float(row['relative_abundance']))
    fig, axes = plt.subplots(1, 2, figsize=(22, 10))
    for ax, group, title in zip(axes, GROUPS, ('CPP D30', 'CPP D51')):
        for animal, color in COLORS.items():
            x, y = data[(animal, group)]
            assert len(x) and all(v>0 for v in y)
            ax.plot(x, y, color=color, lw=1.8, label=f'Animal {animal}')
        ax.set(xscale='log', yscale='log', xlabel='Clonotype rank', ylabel='Relative abundance')
        ax.set_title(title, pad=12)
        ax.grid(alpha=.18)
        ax.set_axisbelow(True)
        ax.spines[['top', 'right']].set_visible(False)
        ax.xaxis.labelpad = ax.yaxis.labelpad = 12
    fig.suptitle('CPP D30 versus CPP D51 | Raw pooled replicates',
                 fontsize=23, fontweight='bold', y=.975)
    handles, labels = axes[0].get_legend_handles_labels()
    legend = fig.legend(handles, labels, loc='lower center', bbox_to_anchor=(.5,.02),
        ncol=3, frameon=False, prop={'size':23,'weight':'bold'})
    fig.tight_layout(rect=(0,.11,1,.94), w_pad=3)
    fig.canvas.draw()
    for t in fig.findobj(match=Text):
        t.set_fontsize(23)
        t.set_fontweight('bold')
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    visible = [t for t in fig.findobj(match=Text) if t.get_visible() and t.get_text()]
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' for t in visible)
    output = HERE/'CPP_vs_CPPdofS_rank_curves_by_group.png'
    for ext in ('.png','.pdf'):
        path = output.with_suffix(ext)
        backup = path.with_name(path.stem+'_before_font23'+ext)
        if path.exists() and not backup.exists(): shutil.copy2(path,backup)
        fig.savefig(path, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print('Updated PNG and PDF; all text verified bold 23 pt.')


if __name__ == '__main__':
    main()
