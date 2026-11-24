#!/usr/bin/env python3
"""Create an animal-split scCPP/scDPP1 isotype pie grid."""
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


HERE = Path(__file__).resolve().parent
SOURCE = HERE / 'single_cell_isotype_frequency_by_animal_tissue.csv'
OUTPUT = HERE / 'single_cell_isotype_scCPP_scDPP1_pie_grid_by_animal.png'
ANIMALS = ('47', '48', '49')
TISSUES = ('CPP', 'DPP')
ISOTYPES = ('IgA', 'IgG', 'IgM', 'NoIso')
DISPLAY = {'CPP': 'scCPP', 'DPP': 'scDPP1'}
PALETTES = {
    '47': {'IgA': '#4A90C3', 'IgG': '#83B6D8', 'IgM': '#C9E1EF', 'NoIso': '#E8F3F9'},
    '48': {'IgA': '#F3A45A', 'IgG': '#F8C18A', 'IgM': '#FCE1C3', 'NoIso': '#FFF1E3'},
    '49': {'IgA': '#74B66C', 'IgG': '#A3D19C', 'IgM': '#D1EBCB', 'NoIso': '#ECF7E9'},
}
TITLE_COLORS = {'47': '#2E76A8', '48': '#D97722', '49': '#4B9345'}


def main():
    data = pd.read_csv(SOURCE)
    expected = {(animal, tissue, iso) for animal in ANIMALS
                for tissue in TISSUES for iso in ISOTYPES}
    assert set(zip(data.animal.astype(str), data.tissue, data.isotype)) == expected

    fig, axes = plt.subplots(3, 2, figsize=(16, 19))
    for row, animal in enumerate(ANIMALS):
        for column, tissue in enumerate(TISSUES):
            ax = axes[row, column]
            subset = data[(data.animal.astype(str) == animal) & (data.tissue == tissue)]
            values = (subset.set_index('isotype').reindex(ISOTYPES)
                      .percent_frequency.to_numpy())
            wedges, _ = ax.pie(
                values, colors=[PALETTES[animal][iso] for iso in ISOTYPES],
                startangle=90, counterclock=False,
                wedgeprops={'edgecolor': 'white', 'linewidth': .9},
            )
            for wedge, value in zip(wedges, values):
                if value < .1:
                    continue
                angle = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
                x, y = np.cos(angle), np.sin(angle)
                ax.annotate(f'{value:.1f}%', xy=(.98*x, .98*y),
                            xytext=(1.16*x + (.06 if x >= 0 else -.06), 1.16*y),
                            ha='left' if x >= 0 else 'right', va='center',
                            fontsize=15, fontweight='bold',
                            arrowprops={'arrowstyle': '-', 'color': '#666', 'lw': .7,
                                        'shrinkA': 0, 'shrinkB': 0})
            ax.set_title(f'Animal {animal}, {DISPLAY[tissue]}', fontsize=20,
                         fontweight='bold', color='black', pad=38)
            ax.axis('equal')

    handles = [plt.Rectangle((0, 0), 1, 1, facecolor=PALETTES[animal][iso],
                             edgecolor='#888888', linewidth=.6)
               for animal in ANIMALS for iso in ISOTYPES]
    labels = [f'{animal} · {iso}' for animal in ANIMALS for iso in ISOTYPES]
    fig.legend(handles, labels, title='Animal · Isotype', loc='center left',
               bbox_to_anchor=(.79, .5), frameon=False, fontsize=17,
               title_fontsize=19, handlelength=2.6, handleheight=1.6,
               labelspacing=.9, handletextpad=.8)
    fig.suptitle('Single-cell isotype composition by animal and tissue\n(replicates pooled)',
                 fontsize=25, fontweight='bold')
    fig.tight_layout(rect=(0, 0, .79, .94), h_pad=4.5, w_pad=4)
    fig.savefig(OUTPUT, dpi=300, bbox_inches='tight')
    plt.close(fig)
    print(f'Created {OUTPUT.name}')


if __name__ == '__main__':
    main()
