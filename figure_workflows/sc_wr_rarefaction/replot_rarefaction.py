from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text

source=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_mixed_model_overlap/rarefaction_curves.csv')
curves=pd.read_csv(source, dtype={'Animal':str})
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
fig,axs=plt.subplots(1,2,figsize=(14,6),sharey=True)
for ax,tissue in zip(axs,('CPP','DPP1')):
    for (method,animal),z in curves[curves.Tissue==tissue].groupby(['Method','Animal']):
        ax.plot(z.Depth,z.Richness_mean,color=colors[animal],ls='-' if method=='sc' else '--',lw=2,label=f'{method} Animal {animal}')
    ax.set_title({'CPP':'IPP','DPP1':'JPP1'}[tissue],fontweight='bold')
    ax.set_xlabel('Sequences sampled');ax.set_ylabel('Expected richness')
    ax.grid(alpha=.2);ax.spines[['top','right']].set_visible(False)
h,l=axs[0].get_legend_handles_labels()
fig.legend(h,l,loc='center left',bbox_to_anchor=(.88,.5),frameon=False)
fig.suptitle('Rarefaction curves: exact CDRH3 AA',fontweight='bold',fontsize=16)
fig.tight_layout(rect=(0,.02,.87,.92))
fig.canvas.draw()
for text in fig.findobj(match=Text):
    text.set_fontweight('bold');text.set_color('black')
fig.savefig('/tmp/vido_sc_wr_rarefaction/rarefaction_curves_all_repertoires.png',dpi=300,bbox_inches='tight')
