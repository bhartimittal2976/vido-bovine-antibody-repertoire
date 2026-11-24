import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn2_unweighted
def pct(n,total):
 value=100*n/total
 return '<0.01%' if 0<value<.01 else f'{value:.2f}%'

OUT=Path(__file__).resolve().parent
rows={int(r['mask']):r for r in csv.DictReader((OUT/'exclusive_intersections.csv').open())}
counts=lambda m:int(rows[m]['exclusive_cluster_count'])-int(rows[m]['global_singletons'])
a,b,shared=counts(4),counts(8),counts(12)
s1,s2=int(rows[4]['global_singletons']),int(rows[8]['global_singletons'])
assert (a,b,shared)==(322,332,12)
fig,(ax,info)=plt.subplots(1,2,figsize=(23,12),gridspec_kw={'width_ratios':[1.2,1]})
v=venn2_unweighted(subsets=(a,b,shared),set_labels=('scCPP','scDPP1'),set_colors=('#e6550d','#fdae6b'),ax=ax)
for rid,n in zip(('10','01','11'),(a,b,shared)):
 v.get_label_by_id(rid).set_text(f'{n:,}\n({pct(n,a+b+shared)})');v.get_label_by_id(rid).set_fontsize(18)
ax.set_title('sc-only multi-sequence clusters\nNo WR sequences present',fontsize=16,fontweight='bold')
info.axis('off');info.text(0,.82,f'Clusters shared only between sc tissues: {shared:,}\n\nsc-only multi-sequence clusters: {a+b+shared:,}\n\nSingletons (one sequence total)\nscCPP: {s1:,}\nscDPP1: {s2:,}\nTotal sc singletons: {s1+s2:,}',fontsize=14,va='top',linespacing=1.7)
fig.suptitle('Single-cell clusters and singletons absent from WR',fontsize=18,fontweight='bold')
fig.text(.5,.045,'All animals and replicates pooled. Clusters contain ≥2 sequences in the full merged dataset.\nVenn percentages use the 666 sc-only multi-sequence clusters. Areas are schematic.',ha='center',fontsize=11)
from matplotlib.text import Text
import shutil
for text in fig.findobj(match=Text):
 text.set_fontsize(23);text.set_fontweight('bold');text.set_color('black')
fig.tight_layout(rect=(0,.12,1,.93))
fig.canvas.draw()
assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' and t.get_color()=='black' for t in fig.findobj(match=Text) if t.get_text())
for ext in ('png','pdf'):
 original=OUT/f'sc_only_clusters_and_singletons.{ext}'
 backup=OUT/f'sc_only_clusters_and_singletons_before_font23.{ext}'
 if original.exists() and not backup.exists():shutil.copy2(original,backup)
for ext in ('png','pdf'):fig.savefig(OUT/f'sc_only_clusters_and_singletons.{ext}',dpi=300,bbox_inches='tight')
plt.close(fig)
print('Updated PNG and PDF; all labels black, bold, 23 pt.')
