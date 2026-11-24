#!/usr/bin/env python3
"""Panel A: paired animal Shannon effective diversity at common rarefaction depth."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

source = Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_mixed_model_overlap/pooled_effective_diversity.csv')
out = Path('/tmp/vido_panel_a')
data = pd.read_csv(source, dtype={'Animal':str})
assert len(data)==12 and set(data.Rarefaction_depth)=={4507}
assert not data.duplicated(['Method','Animal','Tissue']).any()
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
fig, axes=plt.subplots(1,2,figsize=(9,5),sharey=True)
for ax, method, title in zip(axes,('wr','sc'),('Whole repertoire (WR)','Single cell (SC)')):
    subset=data[data.Method==method].set_index(['Animal','Tissue'])
    for animal in ('47','48','49'):
        values=[subset.loc[(animal,t),'Shannon_effective'] for t in ('CPP','DPP1')]
        ax.plot([0,1],values,color=colors[animal],marker='o',linewidth=2.5,markersize=9)
    ax.set_xticks([0,1],['IPP','JPP1'],fontweight='bold')
    ax.set_xlim(-.22,1.22)
    ax.set_title(title,fontweight='bold',fontsize=14)
    ax.grid(axis='y',alpha=.2)
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=11,colors='black')
    for t in ax.get_yticklabels():t.set_fontweight('bold')
axes[0].set_ylabel('Shannon effective diversity',fontsize=12,fontweight='bold')
axes[0].set_ylim(0,4800)
handles=[Line2D([0],[0],color=colors[a],marker='o',lw=2.5,markersize=7,label=f'Animal {a}') for a in colors]
fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,prop={'weight':'bold','size':10},bbox_to_anchor=(.5,.01))
fig.suptitle('Shannon effective diversity by tissue',fontsize=16,fontweight='bold')
fig.tight_layout(rect=(0,.1,1,.93))
fig.savefig(out/'panel_a_shannon_effective_WR_SC_IPP_JPP1.png',dpi=300,bbox_inches='tight')
fig.savefig(out/'panel_a_shannon_effective_WR_SC_IPP_JPP1.pdf',bbox_inches='tight')
plt.close(fig)
selected=data[['Method','Animal','Tissue','Raw_sequences','Rarefaction_depth','Shannon_effective','Shannon_effective_sd']].copy()
selected['Tissue']=selected.Tissue.replace({'CPP':'IPP','DPP1':'JPP1'})
selected.to_csv(out/'panel_a_shannon_effective_values.csv',index=False)
