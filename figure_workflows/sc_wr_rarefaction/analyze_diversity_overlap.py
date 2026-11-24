#!/usr/bin/env python3
import sys,itertools
from pathlib import Path
from collections import Counter
import numpy as np,pandas as pd
from scipy.special import gammaln
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent; sys.path.insert(0,str(OUT.parent))
import analyze_sc_wr_pooled_diversity as core
GROUPS=[('sc','CPP'),('sc','DPP1'),('wr','CPP'),('wr','DPP1')]; COLORS=core.ANIMAL_COLORS
def eff(c):
 x=np.array(list(c.values()),float); p=x/x.sum(); return len(x),np.exp(-(p*np.log(p)).sum()),1/(p*p).sum()
def draw(c,n,rng):
 keys=np.array(list(c)); x=np.array(list(c.values()),np.int64); y=rng.multivariate_hypergeometric(x,n); return Counter(dict(zip(keys[y>0],y[y>0])))
def overlap(a,b):
 sa,sb=set(a),set(b); jac=len(sa&sb)/len(sa|sb); keys=sa|sb
 pa=np.array([a.get(k,0) for k in keys],float); pb=np.array([b.get(k,0) for k in keys],float); pa/=pa.sum(); pb/=pb.sum()
 mh=2*np.dot(pa,pb)/(np.dot(pa,pa)+np.dot(pb,pb)); return jac,mh
def expected_richness(c,n):
 vals=np.array(list(c.values()),dtype=np.int64); abundance,freq=np.unique(vals,return_counts=True); N=vals.sum()
 logmiss=gammaln(N-abundance+1)-gammaln(N-abundance-n+1)-gammaln(N+1)+gammaln(N-n+1)
 logmiss=np.where(N-abundance<n,-np.inf,logmiss)
 return np.sum(freq*(1-np.exp(logmiss)))
def main():
 libs,_=core.read_fasta(); pooled={}
 for p,a,t in [(p,a,t) for p in core.PLATFORMS for a in core.ANIMALS for t in core.TISSUES]:
  c=Counter()
  for k,v in libs.items():
   if k[:3]==(p,a,t): c.update(v)
  pooled[(p,a,t)]=c
 depth=min(map(lambda c:sum(c.values()),pooled.values())); rng=np.random.default_rng(core.SEED+10); rows=[]; rare={}
 for k,c in sorted(pooled.items()):
  vals=[]
  for _ in range(100): vals.append(eff(draw(c,depth,rng)))
  v=np.array(vals); p,a,t=k; rows.append((p,a,t,core.DISPLAY[(p,t)],sum(c.values()),depth,*v.mean(0),*v.std(0,ddof=1))); rare[k]=draw(c,depth,rng)
 cols=['Method','Animal','Tissue','Group','Raw_sequences','Rarefaction_depth','Richness','Shannon_effective','Simpson_effective','Richness_sd','Shannon_effective_sd','Simpson_effective_sd']
 df=pd.DataFrame(rows,columns=cols); df.to_csv(OUT/'pooled_effective_diversity.csv',index=False)
 # Paired animal plots requested: method within each tissue.
 for tissue in core.TISSUES:
  fig,axs=plt.subplots(1,3,figsize=(16,6)); metrics=['Richness','Shannon_effective','Simpson_effective']
  for ax,m in zip(axs,metrics):
   for a in core.ANIMALS:
    z=df[(df.Animal==a)&(df.Tissue==tissue)].set_index('Method'); ax.plot([0,1],[z.loc['sc',m],z.loc['wr',m]],'-o',color=COLORS[a],lw=2,ms=8,label='Animal '+a)
   ax.set_xticks([0,1],[f'sc{tissue}',f'wr{tissue}'],fontweight='bold'); ax.set_title(m.replace('_',' '),fontweight='bold'); ax.grid(axis='y',alpha=.2); ax.spines[['top','right']].set_visible(False)
  h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='center left',bbox_to_anchor=(.91,.5),frameon=False); fig.suptitle(f'sc versus wr within {tissue}\nExact CDRH3 AA; pooled replicates; rarefied n={depth:,}',fontweight='bold',fontsize=16); fig.tight_layout(rect=(0,.02,.9,.9)); fig.savefig(OUT/f'paired_sc_vs_wr_{tissue}_effective_diversity.png',dpi=300,bbox_inches='tight'); plt.close(fig)
 # Rarefaction curves over the common comparable range.
 depths=np.unique(np.linspace(max(100,min(depth,100)),depth,18,dtype=int)); cr=[]
 for k,c in sorted(pooled.items()):
  for d in depths:
   cr.append((*k,core.DISPLAY[(k[0],k[2])],d,expected_richness(c,int(d)),np.nan))
 curves=pd.DataFrame(cr,columns=['Method','Animal','Tissue','Group','Depth','Richness_mean','Richness_sd']); curves.to_csv(OUT/'rarefaction_curves.csv',index=False)
 fig,axs=plt.subplots(1,2,figsize=(14,6),sharey=True)
 for ax,tissue in zip(axs,core.TISSUES):
  for (method,animal),z in curves[curves.Tissue==tissue].groupby(['Method','Animal']): ax.plot(z.Depth,z.Richness_mean,color=COLORS[animal],ls='-' if method=='sc' else '--',lw=2,label=f'{method} Animal {animal}')
  ax.set_title(tissue,fontweight='bold'); ax.set_xlabel('Sequences sampled'); ax.set_ylabel('Expected richness'); ax.grid(alpha=.2); ax.spines[['top','right']].set_visible(False)
 h,l=axs[0].get_legend_handles_labels(); fig.legend(h,l,loc='center left',bbox_to_anchor=(.88,.5),frameon=False); fig.suptitle('Rarefaction curves: exact CDRH3 AA',fontweight='bold',fontsize=16); fig.tight_layout(rect=(0,.02,.87,.92)); fig.savefig(OUT/'rarefaction_curves_all_repertoires.png',dpi=300,bbox_inches='tight'); plt.close(fig)
 # Mean overlap over 50 independent equal-depth rarefactions.
 keys=sorted(pooled); orng=np.random.default_rng(core.SEED+12); pairvals={(i,j):[] for i,j in itertools.combinations(range(len(keys)),2)}
 for _ in range(50):
  samples=[draw(pooled[k],depth,orng) for k in keys]
  for pair in pairvals: pairvals[pair].append(overlap(samples[pair[0]],samples[pair[1]]))
 ores=[]
 for (i,j),vals in pairvals.items():
  a,b=keys[i],keys[j]; v=np.array(vals); ores.append((core.DISPLAY[(a[0],a[2])]+'_'+a[1],core.DISPLAY[(b[0],b[2])]+'_'+b[1],*v.mean(0),*v.std(0,ddof=1)))
 odf=pd.DataFrame(ores,columns=['Repertoire_1','Repertoire_2','Jaccard','Morisita_Horn','Jaccard_sd','Morisita_Horn_sd']); odf.to_csv(OUT/'pairwise_repertoire_overlap.csv',index=False)
 labels=[core.DISPLAY[(k[0],k[2])]+'_'+k[1] for k in keys]
 for metric,cmap in [('Jaccard','Blues'),('Morisita_Horn','Greens')]:
  mat=np.eye(len(keys))
  for _,r in odf.iterrows(): i=labels.index(r.Repertoire_1); j=labels.index(r.Repertoire_2); mat[i,j]=mat[j,i]=r[metric]
  pd.DataFrame(mat,index=labels,columns=labels).to_csv(OUT/f'{metric}_overlap_matrix.csv')
  fig,ax=plt.subplots(figsize=(10,9)); im=ax.imshow(mat,vmin=0,vmax=1,cmap=cmap); ax.set_xticks(range(len(labels)),labels,rotation=60,ha='right'); ax.set_yticks(range(len(labels)),labels); fig.colorbar(im,ax=ax,label=metric.replace('_','-')); ax.set_title(f'{metric.replace("_","-")} overlap\nRarefied n={depth:,}; 50 repeats',fontweight='bold'); fig.tight_layout(); fig.savefig(OUT/f'{metric}_overlap_heatmap.png',dpi=300,bbox_inches='tight'); plt.close(fig)
 print(f'Prepared mixed-model inputs, curves and overlap at depth={depth:,}')
if __name__=='__main__': main()
