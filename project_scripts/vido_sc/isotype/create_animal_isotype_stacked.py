#!/usr/bin/env python3
"""Animal-specific 100% stacked bars with the original animal/isotype palette."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.patches import Patch
import numpy as np
from create_animal_split_isotype_pie_grid import PALETTES, ANIMALS, ISOTYPES
HERE=Path(__file__).resolve().parent
plt.rcParams.update({'font.size':23,'font.weight':'bold','axes.labelsize':23,
                     'axes.labelweight':'bold','axes.titlesize':23,'axes.titleweight':'bold',
                     'xtick.labelsize':23,'ytick.labelsize':23})


def main():
    with (HERE/'single_cell_isotype_frequency_by_animal_tissue.csv').open() as f:
        rows=list(csv.DictReader(f))
    counts={(r['animal'],r['tissue'],r['isotype']):int(r['raw_count']) for r in rows}
    fig,axes=plt.subplots(1,3,figsize=(25,11),sharey=True)
    fig.subplots_adjust(left=.055,right=.64,bottom=.12,top=.82,wspace=.20)
    handles=[];labels=[];table_rows=[];row_colors=[]
    for ax,animal in zip(axes,ANIMALS):
        values=np.array([[counts[(animal,t,i)] for i in ISOTYPES] for t in ('CPP','DPP')],dtype=float)
        values=100*values/values.sum(axis=1,keepdims=True)
        assert np.allclose(values.sum(axis=1),100)
        bottom=np.zeros(2)
        for j,iso in enumerate(ISOTYPES):
            color=PALETTES[animal][iso]
            ax.bar([0,.45],values[:,j],bottom=bottom,width=.22,color=color,
                   edgecolor='white',linewidth=.6)
            bottom+=values[:,j]
            handles.append(Patch(facecolor=color,edgecolor='#888888',linewidth=.6))
            labels.append(f'{animal} · {iso}')
            table_rows.append([f'{animal} · {iso}',f'{values[0,j]:.2f}',f'{values[1,j]:.2f}'])
            row_colors.append(color)
        ax.set_xlim(-.34,.79);ax.set_ylim(0,102)
        ax.set_yticks(np.arange(0,101,20))
        ax.set_xticks([0,.45],['scIPP','scJPP1'])
        ax.set_title(f'Animal {animal}',pad=8)
        ax.spines[['top','right']].set_visible(False)
        ax.grid(axis='y',alpha=.18);ax.set_axisbelow(True)
        ax.tick_params(axis='x',length=0,pad=10)
    axes[0].set_ylabel('Frequency (%)',labelpad=12)
    side=fig.add_axes([.67,.13,.32,.68])
    side.axis('off')
    table=side.table(cellText=table_rows,
                     colLabels=['Animal · Isotype','scIPP (%)','scJPP1 (%)'],
                     cellLoc='center',colWidths=[.46,.27,.27],bbox=[0,0,1,1])
    table.auto_set_font_size(False)
    table.set_fontsize(23)
    for (row,col),cell in table.get_celld().items():
        cell.set_edgecolor('#BBBBBB');cell.set_linewidth(.7)
        cell.get_text().set_fontweight('bold')
        if row==0:
            cell.set_facecolor('#EEEEEE')
        elif col==0:
            cell.set_facecolor(row_colors[row-1])
    fig.suptitle('Single-cell isotype composition by animal and tissue\n(replicates pooled)',
                 fontsize=23,fontweight='bold',y=.96)
    fig.canvas.draw()
    for text in fig.findobj(match=Text):
        text.set_fontsize(23);text.set_fontweight('bold')
    fig.canvas.draw()
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold'
               for t in fig.findobj(match=Text) if t.get_text())
    for ext in ('png','pdf'):
        output=HERE/f'single_cell_isotype_scCPP_scDPP1_stacked_by_animal.{ext}'
        fig.savefig(output,dpi=300,bbox_inches='tight');print(output.name)
    plt.close(fig)

if __name__=='__main__':main()
