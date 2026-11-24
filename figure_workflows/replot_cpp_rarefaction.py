from pathlib import Path
from collections import defaultdict
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/replicate_comparison/diversity/targeted_pooled_replicate_comparisons')
data=defaultdict(lambda:([],[]))
with (base/'CPP_vs_CPPdofS_rarefaction_curves.csv').open() as f:
 for r in csv.DictReader(f):
  x,y=data[(r['animal'],r['group'])];x.append(int(r['depth']));y.append(float(r['expected_richness']))
fig,axes=plt.subplots(1,2,figsize=(16,7))
for ax,group,title in zip(axes,('CPPdofS D30','CPP D51'),('IPP D30','IPP D51')):
 for animal,color in [('47','#1F77B4'),('48','#F28E2B'),('49','#59A14F')]:
  x,y=data[(animal,group)];ax.plot(x,y,color=color,lw=1.6,label=f'Animal {animal}')
 ax.set_title(title,fontsize=18,fontweight='bold',color='black')
 ax.set_xlabel('Sequences sampled',fontsize=15,fontweight='bold',color='black')
 ax.set_ylabel('Expected exact CDRH3 richness',fontsize=15,fontweight='bold',color='black')
 ax.grid(alpha=.18);ax.legend(frameon=False,prop={'size':14,'weight':'bold'})
 for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontsize(14);t.set_fontweight('bold');t.set_color('black')
depth=max(max(v[0]) for v in data.values())
fig.suptitle(f'IPP D30 versus IPP D51 | Common depth range: 0–{depth:,} sequences',fontsize=20,fontweight='bold',color='black')
fig.tight_layout(rect=(0,0,1,.92),w_pad=2)
fig.savefig('/tmp/CPP_vs_CPPdofS_rarefaction_curves_by_group.png',dpi=220,bbox_inches='tight')
