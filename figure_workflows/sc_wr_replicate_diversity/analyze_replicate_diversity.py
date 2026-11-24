#!/usr/bin/env python3
import sys
from pathlib import Path
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FormatStrFormatter
import numpy as np, pandas as pd
from statsmodels.stats.multicomp import pairwise_tukeyhsd
OUT=Path(__file__).resolve().parent; sys.path.insert(0,str(OUT.parent))
import analyze_sc_wr_pooled_diversity as core
GROUPS=('scCPP','scDPP1','wrCPP','wrDPP1'); METRICS=core.METRICS
MARK={'1':'o','2':'s','a':'o','b':'s'}; OFF={'1':-.07,'a':-.07,'2':.07,'b':.07}
def p_label(p):
 if p < .0001: return '****', 'p<0.0001'
 if p < .001: return '***', f'p={p:.4f}'
 if p < .01: return '**', f'p={p:.4f}'
 if p < .05: return '*', f'p={p:.4f}'
 return 'ns', f'p={p:.3f}'
def main():
 libs,_=core.read_fasta(); expected={(p,a,t,r) for p in core.PLATFORMS for a in core.ANIMALS for t in core.TISSUES for r in (('1','2') if p=='sc' else ('a','b'))}
 if expected-set(libs): raise ValueError(f'Missing libraries: {sorted(expected-set(libs))}')
 depth=min(sum(libs[k].values()) for k in expected); rng=np.random.default_rng(core.SEED+2); rows=[]
 for p,a,t,r in sorted(expected):
  c=libs[(p,a,t,r)]; obs=core.diversity(c); means,sds=core.rarefy(c,depth,rng)
  rows.append((p,a,t,r,core.DISPLAY[(p,t)],sum(c.values()),len(c),depth,*obs,*means,*sds))
 cols=['platform','animal','tissue','replicate','display_group','raw_sequences','unique_exact_cdrh3','rarefaction_depth','observed_Richness','observed_Shannon','observed_Simpson','rarefied_Richness','rarefied_Shannon','rarefied_Simpson','rarefied_Richness_sd','rarefied_Shannon_sd','rarefied_Simpson_sd']
 df=pd.DataFrame(rows,columns=cols); df.to_csv(OUT/'replicate_diversity_by_animal_tissue.csv',index=False); ts=[]
 for m in METRICS:
  z=pairwise_tukeyhsd(df['rarefied_'+m],df.display_group); q=pd.DataFrame(z._results_table.data[1:],columns=z._results_table.data[0]); q.insert(0,'metric',m); ts.append(q)
 tukey=pd.concat(ts,ignore_index=True); tukey.to_csv(OUT/'replicate_diversity_Tukey_HSD_all_pairwise.csv',index=False)
 animals=[Line2D([0],[0],marker='o',ls='',color=core.ANIMAL_COLORS[a],label='Animal '+a,markersize=9) for a in core.ANIMALS]
 reps=[Line2D([0],[0],marker=x,ls='',color='black',label='Replicate '+r,markersize=8) for r,x in [('1/a','o'),('2/b','s')]]
 def draw(groups,name,title):
  fig,axs=plt.subplots(1,3,figsize=(18,6.5)); sub=df[df.display_group.isin(groups)]
  for ax,m in zip(axs,METRICS):
   for _,v in sub.iterrows(): ax.scatter(groups.index(v.display_group)+OFF[v.replicate],v['rarefied_'+m],s=78,marker=MARK[v.replicate],color=core.ANIMAL_COLORS[v.animal],edgecolor='white',lw=.6,zorder=3)
   means=sub.groupby('display_group')['rarefied_'+m].mean(); ax.scatter(range(len(groups)),[means[g] for g in groups],marker='_',s=650,lw=3,color='black',zorder=4); ttl=m+'\nTukey HSD across four groups'
   if len(groups)==2:
    hit=tukey[(tukey.metric==m)&(((tukey.group1==groups[0])&(tukey.group2==groups[1]))|((tukey.group2==groups[0])&(tukey.group1==groups[1])))].iloc[0]; stars,ptext=p_label(float(hit['p-adj'])); ttl=m+f"\nTukey HSD: {stars}, adjusted {ptext}"
   ax.set_title(ttl,fontweight='bold'); ax.set_xticks(range(len(groups)),groups,fontweight='bold'); ax.set_ylabel(m,fontweight='bold'); ax.grid(axis='y',alpha=.2); ax.spines[['top','right']].set_visible(False)
   if m=='Simpson': ax.yaxis.set_major_formatter(FormatStrFormatter('%.6f'))
  fig.legend(handles=animals+reps,loc='center left',bbox_to_anchor=(.91,.5),frameon=False); fig.suptitle(title+f'\nAll replicates rarefied to n={depth:,} sequences',fontsize=17,fontweight='bold'); fig.tight_layout(rect=(0,.03,.90,.88)); fig.savefig(OUT/name,dpi=300,bbox_inches='tight'); plt.close(fig)
 draw(GROUPS,'replicate_diversity_all_groups_Tukey_HSD.png','Replicate-level exact CDRH3 diversity')
 for a,b in [('scCPP','wrCPP'),('scDPP1','wrDPP1'),('scCPP','scDPP1'),('wrCPP','wrDPP1')]: draw((a,b),f'{a}_versus_{b}_replicate_Tukey_HSD.png',f'{a} versus {b}: replicate-level exact CDRH3 diversity')
 # Supplementary WR-only analysis at the much larger common WR replicate depth.
 wrkeys=sorted(k for k in expected if k[0]=='wr'); wrdepth=min(sum(libs[k].values()) for k in wrkeys)
 wrrng=np.random.default_rng(core.SEED+3); wrrows=[]
 for p,a,t,r in wrkeys:
  c=libs[(p,a,t,r)]; obs=core.diversity(c); means,sds=core.rarefy(c,wrdepth,wrrng)
  wrrows.append((p,a,t,r,core.DISPLAY[(p,t)],sum(c.values()),len(c),wrdepth,*obs,*means,*sds))
 wrdf=pd.DataFrame(wrrows,columns=cols); wrdf.to_csv(OUT/'wr_only_replicate_diversity_by_animal_tissue.csv',index=False); wrts=[]
 for m in METRICS:
  z=pairwise_tukeyhsd(wrdf['rarefied_'+m],wrdf.display_group); q=pd.DataFrame(z._results_table.data[1:],columns=z._results_table.data[0]); q.insert(0,'metric',m); wrts.append(q)
 wrtukey=pd.concat(wrts,ignore_index=True); wrtukey.to_csv(OUT/'wr_only_replicate_diversity_Tukey_HSD.csv',index=False)
 fig,axs=plt.subplots(1,3,figsize=(18,6.5)); wgroups=('wrCPP','wrDPP1')
 for ax,m in zip(axs,METRICS):
  for _,v in wrdf.iterrows(): ax.scatter(wgroups.index(v.display_group)+OFF[v.replicate],v['rarefied_'+m],s=78,marker=MARK[v.replicate],color=core.ANIMAL_COLORS[v.animal],edgecolor='white',lw=.6,zorder=3)
  means=wrdf.groupby('display_group')['rarefied_'+m].mean(); ax.scatter([0,1],[means[g] for g in wgroups],marker='_',s=650,lw=3,color='black',zorder=4)
  hit=wrtukey[wrtukey.metric==m].iloc[0]; stars,ptext=p_label(float(hit['p-adj'])); ax.set_title(f'{m}\nTukey HSD: {stars}, adjusted {ptext}',fontweight='bold'); ax.set_xticks([0,1],wgroups,fontweight='bold'); ax.set_ylabel(m,fontweight='bold'); ax.grid(axis='y',alpha=.2); ax.spines[['top','right']].set_visible(False)
  if m=='Simpson': ax.yaxis.set_major_formatter(FormatStrFormatter('%.6f'))
 fig.legend(handles=animals+reps,loc='center left',bbox_to_anchor=(.91,.5),frameon=False); fig.suptitle(f'wrCPP versus wrDPP1: WR-only replicate diversity\nWR replicates rarefied to n={wrdepth:,} sequences',fontsize=17,fontweight='bold'); fig.tight_layout(rect=(0,.03,.90,.88)); fig.savefig(OUT/'wrCPP_versus_wrDPP1_WRdepth_replicate_Tukey_HSD.png',dpi=300,bbox_inches='tight'); plt.close(fig)
 (OUT/'README.txt').write_text(f'24 replicate libraries; independently rarefied to {depth:,} sequences (100 draws; seed {core.SEED+2}) for four-group and cross-platform comparisons. A separate WR-only replicate analysis uses the WR common depth of {wrdepth:,} sequences (seed {core.SEED+3}); use this result for the standalone wrCPP-vs-wrDPP1 comparison. Exact amino-acid CDRH3 clonotypes. Animal 47 orange, 48 green, 49 blue; circles=replicate 1/a, squares=2/b.\n\nTechnical replicates within animals are not independent biological units. Tukey analyses are exploratory; pooled animal-level paired analysis remains preferable for biological inference.\n')
 print(f'Created replicate analysis: global depth={depth:,}; WR-only depth={wrdepth:,}')
if __name__=='__main__': main()
