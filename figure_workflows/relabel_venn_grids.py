import csv, sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct')
sys.path.insert(0,str(base))
import create_rarefied_replicate_jaccard_venns as plot
p=plot.OUT/'rarefied_replicate_jaccard_similarity.txt'
with p.open() as f:
    data=list(csv.reader(f,delimiter='\t'))[1:]
rows={(r[0],r[1],r[2]):tuple(r[:3])+tuple(int(x) for x in r[3:14])+tuple(float(x) for x in r[14:]) for r in data}
order=[('CPPdofS','D30'),('CPP','D51')]+list(plot.source.SAMPLES[2:])
for animal in plot.source.ANIMALS:
    fig, axes=plt.subplots(4,3,figsize=(16,19))
    axes=list(axes.flat)
    for ax,(tissue,day) in zip(axes,order):
        plot.draw(ax,rows[(animal,tissue,day)])
        ax.set_title(f"{ {'CPPdofS':'IPP','CPP':'IPP','DPP1':'JPP1','DPP2':'JPP2'}.get(tissue,tissue)} {day}",fontsize=12,fontweight='bold',pad=5)
    for ax in axes[len(order):]: ax.axis('off')
    fig.suptitle(f'Animal {animal}: Clone sharing between replicates — Jaccard similarity',fontsize=18,fontweight='bold',y=.995)
    fig.tight_layout(rect=(0,0,1,.965),h_pad=1.8)
    fig.savefig(f'/tmp/Animal_{animal}_all_samples_rarefied_replicate_jaccard_venn_grid.png',dpi=300,bbox_inches='tight')
    plt.close(fig)
