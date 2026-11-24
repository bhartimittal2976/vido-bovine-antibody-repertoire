import csv,shutil
from pathlib import Path
from collections import Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np
HERE=Path(__file__).resolve().parent
GENES=['IGHV1-14','IGHV1-10','IGHV1-27','IGHV1-17','IGHV1-21','IGHV1-20','IGHV1-7','IGHV1-30','IGHV1-39','IGHV1-25']
COLORS=('#08306B','#08519C','#2171B5','#4292C6','#6BAED6','#9ECAE1','#4C78A8','#72B7B2','#F2CF5B','#E17C05','#BDBDBD')
plt.rcParams.update({'font.size':23,'font.weight':'bold','axes.labelsize':23,'axes.labelweight':'bold','axes.titlesize':23,'axes.titleweight':'bold','xtick.labelsize':23,'ytick.labelsize':23})
with (HERE/'single_cell_IGHV_frequency_by_animal_tissue.csv').open() as f: rows=list(csv.DictReader(f))
groups=[(a,t) for a in ('47','48','49') for t in ('CPP','DPP')]
matrix=[]
for a,t in groups:
 c=Counter({r['first_ighv_call']:int(r['raw_count']) for r in rows if r['animal']==a and r['tissue']==t})
 total=sum(c.values());v=[100*c[g]/total for g in GENES];matrix.append(v+[100-sum(v)])
matrix=np.array(matrix);assert np.allclose(matrix.sum(axis=1),100)
fig,ax=plt.subplots(figsize=(23,10))
left=np.zeros(6);y=np.arange(6);labels=[]
for j,(g,color) in enumerate(zip(GENES+['Other'],COLORS)):
 ax.barh(y,matrix[:,j],left=left,height=.60,color=color,label=g,edgecolor='white',linewidth=.5)
 for k,value in enumerate(matrix[:,j]):
  if value>=5:
   labels.append(ax.text(left[k]+value/2,k,f'{value:.1f}',ha='center',va='center',rotation=90 if value<7 else 0,color='#202020' if color in ('#9ECAE1','#F2CF5B','#BDBDBD') else 'white'))
 left+=matrix[:,j]
ax.set_yticks(y,[f'Animal {a} — '+('scIPP' if t=='CPP' else 'scJPP1') for a,t in groups]);ax.invert_yaxis()
ax.set_xlim(0,100);ax.set_xlabel('IGHV (%)',labelpad=12)
ax.set_title('Single-cell IGHV composition by animal and tissue',pad=12)
ax.grid(axis='x',alpha=.18);ax.set_axisbelow(True)
legend=ax.legend(title='IGHV allele',bbox_to_anchor=(1.005,1),loc='upper left',frameon=False,prop={'size':23,'weight':'bold'},title_fontsize=23,labelspacing=.4)
legend.get_title().set_fontweight('bold')
fig.tight_layout(pad=.7)
fig.canvas.draw()
for t in fig.findobj(match=Text):t.set_fontsize(23);t.set_fontweight('bold')
fig.tight_layout(pad=.7);fig.canvas.draw()
boxes=[t.get_window_extent(fig.canvas.get_renderer()) for t in labels]
for i,b in enumerate(boxes):assert all(not b.overlaps(o) for o in boxes[:i])
output=HERE/'single_cell_IGHV_by_animal_tissue_stacked_top10_plus_Other.png'
for ext in ('.png','.pdf'):
 p=output.with_suffix(ext);backup=p.with_name(p.stem+'_before_font23'+ext)
 if p.exists() and not backup.exists():shutil.copy2(p,backup)
 fig.savefig(p,dpi=300,bbox_inches='tight')
plt.close(fig)
print('Updated PNG and PDF with bold 23 pt text and enlarged legend.')
