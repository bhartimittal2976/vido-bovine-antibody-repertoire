#!/usr/bin/env python3
"""Panel B: per-animal most-abundant clonotype fraction after rarefaction."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

source=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_mixed_model_overlap/clonality_diagnostics/clonality_top_clone_metrics.csv')
out=Path('/tmp/vido_panel_b')
data=pd.read_csv(source,dtype={'Animal':str})
assert len(data)==12 and not data.duplicated(['Method','Animal','Tissue']).any()
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
offsets={'47':-.11,'48':0,'49':.11}
groups=[('wr','CPP','wrIPP'),('wr','DPP1','wrJPP1'),('sc','CPP','scIPP'),('sc','DPP1','scJPP1')]
fig,ax=plt.subplots(figsize=(9,5))
rows=[]
for x,(method,tissue,label) in enumerate(groups):
    for animal in ('47','48','49'):
        row=data[(data.Method==method)&(data.Tissue==tissue)&(data.Animal==animal)].iloc[0]
        value=100*row.rarefied_Top1_fraction
        ax.scatter(x+offsets[animal],value,s=115,color=colors[animal],zorder=3)
        rows.append({'Method':method,'Animal':animal,'Tissue':{'CPP':'IPP','DPP1':'JPP1'}[tissue],'Group':label,'Raw_sequences':row.Raw_sequences,'Rarefaction_depth':4507,'Top1_percent':value,'Top1_percent_sd':100*row.rarefied_Top1_fraction_sd})
ax.set_xticks(range(4),[g[2] for g in groups],fontweight='bold')
ax.set_xlim(-.5,3.5);ax.set_ylim(bottom=0)
ax.set_ylabel('Most abundant clonotype (%)',fontsize=12,fontweight='bold')
ax.set_title('Most abundant clonotype after rarefaction',fontsize=16,fontweight='bold')
ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
ax.tick_params(labelsize=11,colors='black')
for tick in ax.get_yticklabels():tick.set_fontweight('bold')
handles=[Line2D([0],[0],color=colors[a],marker='o',ls='',markersize=8,label=f'Animal {a}') for a in colors]
fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,prop={'weight':'bold','size':10},bbox_to_anchor=(.5,.01))
fig.tight_layout(rect=(0,.1,1,.96))
fig.savefig(out/'panel_b_top_clonotype_WR_SC_IPP_JPP1.png',dpi=300,bbox_inches='tight')
fig.savefig(out/'panel_b_top_clonotype_WR_SC_IPP_JPP1.pdf',bbox_inches='tight')
pd.DataFrame(rows).to_csv(out/'panel_b_top_clonotype_values.csv',index=False)
