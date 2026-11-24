from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.text import Text
from matplotlib.ticker import FormatStrFormatter

src=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_replicate')
out=Path('/tmp/vido_replicate')
df=pd.read_csv(src/'replicate_diversity_by_animal_tissue.csv',dtype={'animal':str,'replicate':str})
tukey=pd.read_csv(src/'replicate_diversity_Tukey_HSD_all_pairwise.csv')
wrdf=pd.read_csv(src/'wr_only_replicate_diversity_by_animal_tissue.csv',dtype={'animal':str,'replicate':str})
wrtukey=pd.read_csv(src/'wr_only_replicate_diversity_Tukey_HSD.csv')
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
metrics=('Richness','Shannon','Simpson'); groups=('scCPP','scDPP1','wrCPP','wrDPP1')
mark={'1':'o','2':'s','a':'o','b':'s'}; off={'1':-.07,'a':-.07,'2':.07,'b':.07}
animals=[Line2D([0],[0],marker='o',ls='',color=colors[a],label='Animal '+a,markersize=9) for a in ('47','48','49')]
reps=[Line2D([0],[0],marker=x,ls='',color='black',label='Replicate '+r,markersize=8) for r,x in [('1/a','o'),('2/b','s')]]
def label(s):return s.replace('CPP','IPP').replace('DPP','JPP')
def p_label(p):
    if p < .0001:return '****','p<0.0001'
    if p < .001:return '***',f'p={p:.4f}'
    if p < .01:return '**',f'p={p:.4f}'
    if p < .05:return '*',f'p={p:.4f}'
    return 'ns',f'p={p:.3f}'
def draw(data, tests, selected, name, title, depth_text):
    fig,axs=plt.subplots(1,3,figsize=(18,6.5));sub=data[data.display_group.isin(selected)]
    for ax,m in zip(axs,metrics):
        for _,v in sub.iterrows():
            ax.scatter(selected.index(v.display_group)+off[v.replicate],v['rarefied_'+m],s=78,marker=mark[v.replicate],color=colors[v.animal],edgecolor='white',lw=.6,zorder=3)
        means=sub.groupby('display_group')['rarefied_'+m].mean()
        ax.scatter(range(len(selected)),[means[g] for g in selected],marker='_',s=650,lw=3,color='black',zorder=4)
        ttl=m+'\nTukey HSD across four groups'
        if len(selected)==2:
            hit=tests[(tests.metric==m)&(((tests.group1==selected[0])&(tests.group2==selected[1]))|((tests.group2==selected[0])&(tests.group1==selected[1])))].iloc[0]
            stars,ptext=p_label(float(hit['p-adj']));ttl=m+f'\nTukey HSD: {stars}, adjusted {ptext}'
        ax.set_title(ttl,fontweight='bold');ax.set_xticks(range(len(selected)),[label(g) for g in selected],fontweight='bold')
        ax.set_ylabel(m,fontweight='bold');ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False)
        if m=='Simpson':ax.yaxis.set_major_formatter(FormatStrFormatter('%.6f'))
    fig.legend(handles=animals+reps,loc='center left',bbox_to_anchor=(.91,.5),frameon=False)
    fig.suptitle(label(title)+f'\n{depth_text}',fontsize=17,fontweight='bold')
    fig.tight_layout(rect=(0,.03,.90,.88))
    fig.canvas.draw()
    for text in fig.findobj(match=Text): text.set_fontweight('bold')
    fig.savefig(out/name,dpi=300,bbox_inches='tight');plt.close(fig)
depth=int(df.rarefaction_depth.iloc[0]);wrdepth=int(wrdf.rarefaction_depth.iloc[0])
draw(df,tukey,groups,'replicate_diversity_all_groups_Tukey_HSD.png','Replicate-level exact CDRH3 diversity',f'All replicates rarefied to n={depth:,} sequences')
for a,b in [('scCPP','wrCPP'),('scDPP1','wrDPP1'),('scCPP','scDPP1'),('wrCPP','wrDPP1')]:
    draw(df,tukey,(a,b),f'{a}_versus_{b}_replicate_Tukey_HSD.png',f'{a} versus {b}: replicate-level exact CDRH3 diversity',f'All replicates rarefied to n={depth:,} sequences')
draw(wrdf,wrtukey,('wrCPP','wrDPP1'),'wrCPP_versus_wrDPP1_WRdepth_replicate_Tukey_HSD.png','wrCPP versus wrDPP1: WR-only replicate diversity',f'WR replicates rarefied to n={wrdepth:,} sequences')
