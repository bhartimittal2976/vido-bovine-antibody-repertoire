#!/usr/bin/env python3
"""Panel C: matched WR-SC similarity by tissue for each animal."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
src=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_mixed_model_overlap/clonality_diagnostics/targeted_presence_vs_abundance_overlap.csv')
out=Path('/tmp/vido_panel_c')
data=pd.read_csv(src,dtype={'Animal':str})
data=data[data.Comparison.isin(['CPP_sc_vs_wr','DPP1_sc_vs_wr'])].copy()
assert len(data)==6 and not data.duplicated(['Animal','Comparison']).any()
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
fig,axes=plt.subplots(1,2,figsize=(9,5))
metrics=[('Jaccard_presence_absence','Jaccard similarity'),('Morisita_Horn_abundance','Morisita–Horn similarity')]
for ax,(metric,title) in zip(axes,metrics):
    for animal in ('47','48','49'):
        d=data[data.Animal==animal].set_index('Comparison')
        values=[d.loc[t,metric] for t in ('CPP_sc_vs_wr','DPP1_sc_vs_wr')]
        ax.plot([0,1],values,color=colors[animal],marker='o',linewidth=2.5,markersize=9)
    ax.set_xticks([0,1],['IPP','JPP1'],fontweight='bold');ax.set_xlim(-.22,1.22)
    ax.set_ylim(bottom=0);ax.set_title(title,fontsize=14,fontweight='bold')
    ax.set_ylabel('Similarity',fontsize=12,fontweight='bold')
    ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
    ax.tick_params(labelsize=11,colors='black')
    for tick in ax.get_yticklabels():tick.set_fontweight('bold')
handles=[Line2D([0],[0],color=colors[a],marker='o',lw=2.5,markersize=7,label=f'Animal {a}') for a in colors]
fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,prop={'weight':'bold','size':10},bbox_to_anchor=(.5,.01))
fig.suptitle('Matched WR–SC similarity by tissue',fontsize=16,fontweight='bold')
fig.tight_layout(rect=(0,.1,1,.93))
fig.savefig(out/'panel_c_WR_SC_similarity_IPP_JPP1.png',dpi=300,bbox_inches='tight')
fig.savefig(out/'panel_c_WR_SC_similarity_IPP_JPP1.pdf',bbox_inches='tight')
data['Tissue']=data.Comparison.map({'CPP_sc_vs_wr':'IPP','DPP1_sc_vs_wr':'JPP1'})
data[['Animal','Tissue','Jaccard_presence_absence','Jaccard_sd','Morisita_Horn_abundance','Morisita_Horn_sd']].to_csv(out/'panel_c_WR_SC_similarity_values.csv',index=False)
