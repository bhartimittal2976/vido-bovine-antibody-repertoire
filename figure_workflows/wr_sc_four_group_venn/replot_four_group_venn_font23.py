import csv,shutil
from pathlib import Path
from collections import Counter
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
from scipy.ndimage import distance_transform_edt
OUT=Path(__file__).resolve().parent
LABELS=('wrCPP','wrDPP1','scCPP','scDPP1')
COLORS=('#3182bd','#9ecae1','#e6550d','#fdae6b')
def pct(n,total):
 v=100*n/total
 return '<0.01%' if 0<v<.01 else f'{v:.2f}%'
with (OUT/'exclusive_intersections.csv').open() as f:
 regions=Counter({int(r['mask']):int(r['exclusive_cluster_count']) for r in csv.DictReader(f)})
with (OUT/'sharing_summary.csv').open() as f:
 summary={r['metric']:int(r['cluster_count_or_sequence_count']) for r in csv.DictReader(f)}
total=summary['total_clusters'];wr=summary['wr_total_clusters'];sc=summary['sc_total_clusters'];shared=summary['wr_sc_shared_clusters']
# Four rotated ellipses; find an interior label location for each exact membership region.
shapes=[(.35,.40,.72,.45,140),(.45,.50,.72,.45,140),(.55,.50,.72,.45,40),(.65,.40,.72,.45,40)]
coords=np.linspace(0,1,1001);x,y=np.meshgrid(coords,coords);masks=np.zeros(x.shape,dtype=np.uint8)
for i,(cx,cy,width,height,angle) in enumerate(shapes):
 a=np.deg2rad(angle);xx=(x-cx)*np.cos(a)+(y-cy)*np.sin(a);yy=-(x-cx)*np.sin(a)+(y-cy)*np.cos(a)
 masks[((xx/(width/2))**2+(yy/(height/2))**2)<=1]|=1<<i
assert set(np.unique(masks))==set(range(16))
fig,(ax,info)=plt.subplots(1,2,figsize=(27,15),gridspec_kw={'width_ratios':[1.5,1]})
for i,(cx,cy,width,height,angle) in enumerate(shapes):ax.add_patch(Ellipse((cx,cy),width,height,angle=angle,facecolor=COLORS[i],edgecolor=COLORS[i],alpha=.35,lw=2))
for m in range(1,16):
 dist=distance_transform_edt(masks==m);iy,ix=np.unravel_index(dist.argmax(),dist.shape)
 assert masks[iy,ix]==m
 ax.text(coords[ix],coords[iy],f'{regions[m]:,}\n({pct(regions[m],total)})',ha='center',va='center',fontsize=23,fontweight='bold')
for label,pos,color in zip(LABELS,[(.08,.71),(.28,.88),(.72,.88),(.92,.71)],COLORS):
 ax.text(*pos,label,ha='center',va='center',fontsize=23,fontweight='bold',color='black')
ax.set(xlim=(-.04,1.04),ylim=(0,1),aspect='equal');ax.axis('off')
info.axis('off')
lines=[f'Total clusters: {total:,}',f'wr total: {wr:,}',f'sc total: {sc:,}',f'Shared wr and sc: {shared:,}','',f'wr only: {wr-shared:,}',f'sc only: {sc-shared:,}','',f'CPP–DPP1 shared only within wr: {regions[3]:,}',f'CPP–DPP1 shared only within sc: {regions[12]:,}','','Singleton clusters (one sequence total)',f"wr: {summary['wr_global_singleton_clusters']:,}",f"sc: {summary['sc_global_singleton_clusters']:,}"]
info.text(0,.90,'\n'.join(lines),transform=info.transAxes,fontsize=23,va='top',linespacing=1.7)
fig.suptitle('CPP and DPP1 cluster sharing: whole repertoire and single cell',fontsize=23,fontweight='bold')
fig.text(.5,.045,'All animals and replicates pooled; 94% clusters including singletons.\nExclusive regions; percentages of all distinct clusters; ellipse areas are schematic.',ha='center',fontsize=23)
from matplotlib.text import Text
for t in fig.findobj(match=Text):
 t.set_fontsize(23);t.set_fontweight('bold');t.set_color('black')
fig.tight_layout(rect=(0,.09,1,.94))
for ext in ('png','pdf'):
 output=OUT/f'wrCPP_wrDPP1_scCPP_scDPP1_venn.{ext}'
 backup=output.with_name(output.stem+'_before_font23.'+ext)
 if output.exists() and not backup.exists():shutil.copy2(output,backup)
 fig.savefig(output,dpi=300,bbox_inches='tight')
plt.close(fig)
print('Updated PNG and PDF; all labels black, bold, 23 pt.')
