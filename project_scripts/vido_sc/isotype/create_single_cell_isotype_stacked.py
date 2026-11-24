#!/usr/bin/env python3
"""Slim 100% stacked bars for pooled single-cell tissue isotype composition."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np
HERE = Path(__file__).resolve().parent
ISOTYPES = ('IgA','IgG','IgM','NoIso')
COLORS = {'IgA':'#B9D7EA','IgG':'#C7E9C0','IgM':'#F2BFC1','NoIso':'#E5D4EF'}
plt.rcParams.update({'font.size':23,'font.weight':'bold','axes.labelweight':'bold',
                     'axes.titleweight':'bold','axes.labelsize':23,'axes.titlesize':23,
                     'xtick.labelsize':23,'ytick.labelsize':23,'legend.fontsize':23})


def main():
    with (HERE/'single_cell_isotype_frequency_by_tissue.csv').open() as f:
        rows=list(csv.DictReader(f))
    lookup={(r['tissue'],r['isotype']):int(r['raw_count']) for r in rows}
    tissues=('CPP','DPP')
    matrix=np.array([[lookup[(t,i)] for i in ISOTYPES] for t in tissues],dtype=float)
    matrix=100*matrix/matrix.sum(axis=1,keepdims=True)
    assert np.allclose(matrix.sum(axis=1),100)
    fig,ax=plt.subplots(figsize=(13,9))
    fig.subplots_adjust(left=.12,right=.58,bottom=.12,top=.83)
    x=np.array([0,.65]); bottom=np.zeros(2); width=.28
    labels=[]
    for j,iso in enumerate(ISOTYPES):
        ax.bar(x,matrix[:,j],bottom=bottom,width=width,color=COLORS[iso],
               edgecolor='white',linewidth=.8,label=iso)
        bottom+=matrix[:,j]
    ax.set_xlim(-.26,.91)
    ax.set_ylim(0,102)
    ax.set_yticks(np.arange(0,101,20))
    ax.set_ylabel('Frequency (%)',labelpad=14)
    ax.set_xticks(x,['scIPP','scJPP1'])
    ax.tick_params(axis='x',length=0,pad=12)
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.18)
    ax.set_axisbelow(True)
    fig.suptitle('Single-cell isotype composition by tissue\n(animals and replicates pooled)',
                  fontsize=23,fontweight='bold',y=.97)
    from matplotlib.patches import Rectangle
    for k, display in enumerate(('scIPP','scJPP1')):
        side=fig.add_axes([.60,.475 if k==0 else .12,.35,.34])
        side.set_xlim(0,1);side.set_ylim(0,1)
        side.set_xticks([]);side.set_yticks([])
        for spine in side.spines.values():
            spine.set_edgecolor('#777777');spine.set_linewidth(1)
        side.text(.5,.90,f'{display} (Isotype%)',ha='center',va='center',fontsize=23,fontweight='bold')
        for j,iso in enumerate(ISOTYPES):
            ypos=.69-j*.16
            side.add_patch(Rectangle((.06,ypos-.025),.10,.05,
                                     facecolor=COLORS[iso],edgecolor='#999999',lw=.5))
            side.text(.20,ypos,f'{iso} ({matrix[k,j]:.2f})',ha='left',va='center')
    fig.canvas.draw()
    for t in fig.findobj(match=Text):
        t.set_fontsize(23);t.set_fontweight('bold')
    fig.canvas.draw()
    renderer=fig.canvas.get_renderer()
    # Text extents exclude the callout leader lines.
    boxes=[Text.get_window_extent(t,renderer) for t in labels]
    for k,box in enumerate(boxes):
        assert all(not box.overlaps(b) for b in boxes[:k]),'Percentage label overlap'
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold'
               for t in fig.findobj(match=Text) if t.get_text())
    for ext in ('png','pdf'):
        output=HERE/f'single_cell_isotype_scCPP_scDPP1_stacked.{ext}'
        fig.savefig(output,dpi=300,bbox_inches='tight')
        print(output.name)
    plt.close(fig)

if __name__=='__main__':main()
