import csv
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/all_tissues_D51/all_animal_d51/ClusterAnimal_d51_all_animal_ANALYSIS_05-08-2026_94pct/all_animals_all_cluster_rank_abundance.csv')
x=[];y=[]
with p.open() as f:
 for r in csv.DictReader(f):
  for key in ('rank_start','rank_end'):x.append(int(r[key]));y.append(float(r['percent_of_all_sequences']))
fig,ax=plt.subplots(figsize=(14,9))
ax.plot(x,y,color='#C51B8A',linewidth=1.8)
ax.set_xscale('log');ax.set_yscale('log');ax.set_xlim(min(x), max(x));ax.set_xlabel('Cluster rank (most to least abundant)',fontsize=16,fontweight='bold',color='black');ax.set_ylabel('Sequence frequency (%)',fontsize=16,fontweight='bold',color='black')
ax.grid(True,which='major',alpha=.2);ax.spines[['top','right']].set_visible(False)
for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontsize(15);t.set_fontweight('bold');t.set_color('black')
fig.suptitle('D51 tissues: all animals — all-cluster rank–abundance',fontsize=21,fontweight='bold',y=.985)
fig.text(.5,.935,'2,586,514 clusters (including singletons); 11,337,819 sequences',ha='center',fontsize=16,fontweight='bold',color='black')
fig.tight_layout(rect=(0,0,1,.90));fig.savefig('/tmp/all_animals_all_cluster_rank_abundance.png',dpi=300,bbox_inches='tight')
