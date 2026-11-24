import csv,shutil
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
from matplotlib.patches import Patch
import numpy as np
HERE=Path(__file__).resolve().parent
ISOTYPES=('IgA','IgG','IgM','NoIso')
COLORS=('#7A0177','#C51B8A','#F1B6DA','#D0D0D0')
plt.rcParams.update({'font.size':23,'font.weight':'bold','axes.labelsize':23,'axes.labelweight':'bold','axes.titlesize':23,'axes.titleweight':'bold','xtick.labelsize':23,'ytick.labelsize':23})
with (HERE/'single_cell_isotype_CDRH3_length_by_tissue_stacked_data.csv').open() as f:rows=list(csv.DictReader(f))
lengths=np.arange(min(int(r['cdrh3_length_aa']) for r in rows),max(int(r['cdrh3_length_aa']) for r in rows)+1)
lookup={(r['tissue'],int(r['cdrh3_length_aa']),r['isotype']):float(r['percent_within_tissue']) for r in rows}
fig,axes=plt.subplots(1,2,figsize=(24,10),sharex=True,sharey=True)
maximum=0
for ax,tissue,title in zip(axes,('CPP','DPP'),('scIPP','scJPP1')):
 bottom=np.zeros(len(lengths))
 for iso,color in zip(ISOTYPES,COLORS):
  values=np.array([lookup.get((tissue,int(n),iso),0) for n in lengths])
  ax.bar(lengths,values,bottom=bottom,width=.86,color=color,edgecolor='white',linewidth=.18)
  bottom+=values
 assert np.isclose(bottom.sum(),100)
 maximum=max(maximum,bottom.max())
 ax.set_title(title,pad=8);ax.set_xlabel('CDRH3 length (aa)',labelpad=12)
 ax.set_xticks(lengths[::5]);ax.set_xlim(lengths[0]-.7,lengths[-1]+.7)
 ax.grid(axis='y',alpha=.2);ax.set_axisbelow(True);ax.spines[['top','right']].set_visible(False)
axes[0].set_ylabel('Frequency within tissue (%)',labelpad=12)
for ax in axes:ax.set_ylim(0,maximum*1.1)
fig.suptitle('Single-cell CDRH3 length distribution stacked by isotype and tissue',fontsize=23,fontweight='bold',y=.98)
fig.legend([Patch(facecolor=c) for c in COLORS],ISOTYPES,title='Isotype',ncol=4,loc='upper center',bbox_to_anchor=(.5,.94),frameon=False,prop={'size':23,'weight':'bold'},title_fontsize=23)
fig.canvas.draw()
for t in fig.findobj(match=Text):t.set_fontsize(23);t.set_fontweight('bold')
fig.tight_layout(rect=(0,0,1,.84),pad=.7,w_pad=1)
fig.canvas.draw()
assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' for t in fig.findobj(match=Text) if t.get_text())
output=HERE/'single_cell_isotype_CDRH3_length_by_tissue_stacked_1x2.png'
for ext in ('.png','.pdf'):
 p=output.with_suffix(ext);backup=p.with_name(p.stem+'_before_font23'+ext)
 if p.exists() and not backup.exists():shutil.copy2(p,backup)
 fig.savefig(p,dpi=300,bbox_inches='tight')
plt.close(fig)
print('Updated PNG and PDF; all text verified bold 23 pt.')
