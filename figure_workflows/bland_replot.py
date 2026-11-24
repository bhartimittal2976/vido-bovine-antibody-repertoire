import sys
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import numpy as np
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/replicate_comparison')
sys.path.insert(0,str(base))
import analyze_replicates as m
print('Reading original sequence data for exact values.',flush=True)
data,*_=m.scan()
specs=[('ighv','IGHV genes'),('isotype','Isotypes'),('length','CDRH3 lengths'),('iso_length','Isotype–CDRH3 lengths')]
fig,ax=plt.subplots(2,2,figsize=(14,11))
for z,(typ,label) in zip(ax.flat,specs):
 all_d=[]
 for a in m.ANIMALS:
  _,p,q=m.vec(m.agg(data,typ,a,'a'),m.agg(data,typ,a,'b'));mean=50*(p+q);d=100*(p-q);all_d.extend(d);z.scatter(mean,d,s=22,alpha=.68,label=f'Animal {a}',color=m.ANIMAL_COL[a])
 md=np.mean(all_d);sd=np.std(all_d,ddof=1);z.axhline(md,color='#333');z.axhline(md+1.96*sd,color='#777',ls='--');z.axhline(md-1.96*sd,color='#777',ls='--');z.set(title=label,xlabel='Mean replicate frequency (%)',ylabel='a − b (percentage points)');z.grid(alpha=.16)
ax[0,0].legend(frameon=False);fig.suptitle('Bland–Altman replicate agreement',fontweight='bold',fontsize=20)
for text in fig.findobj(match=Text):text.set_color('black');text.set_fontweight('bold');text.set_fontsize(14)
fig._suptitle.set_fontsize(20)
fig.tight_layout(rect=(0,0,1,.96));fig.savefig('/tmp/02_bland_altman_agreement.png',dpi=300);plt.close(fig)
print('Plot generated.',flush=True)
