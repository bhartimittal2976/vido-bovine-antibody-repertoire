#!/usr/bin/env python3
"""Paired ultralong CDRH3 frequency in unique single-cell sample barcodes."""
from pathlib import Path
from collections import Counter
import re,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

root=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/vido_sc')
out=Path('/tmp/vido_ul_cells')
rx=re.compile(r'^vidosc_(47|48|49)-(CPP|DPP)([12])_([^_]+)_',re.I)
cells={};records=Counter();header=None;parts=[]
def add():
    if header is None:return
    match=rx.match(header)
    if not match:raise ValueError('Unrecognized header: '+header)
    a,t,rep,barcode=match.groups(); t=t.upper();sequence=''.join(parts).strip()
    if not sequence:raise ValueError('Empty sequence: '+header)
    key=(a,t,rep,barcode);cells[key]=cells.get(key,False) or len(sequence)>=40
    records[(a,t)]+=1
with (root/'all_vido_sc_cdrh3.fasta').open() as f:
    for line in f:
        line=line.strip()
        if line.startswith('>'):
            add();header=line[1:];parts=[]
        elif line:parts.append(line)
    add()
rows=[]
for a in ('47','48','49'):
    for tissue,label in [('CPP','IPP'),('DPP','JPP1')]:
        subset=[ul for (animal,t,rep,barcode),ul in cells.items() if animal==a and t==tissue]
        n=len(subset);ul=sum(subset)
        assert n>0
        rows.append({'animal':a,'tissue':label,'total_cells':n,'ultralong_cells':ul,'ultralong_percent':100*ul/n,'fasta_records':records[(a,tissue)]})
with (out/'ultralong_cdrh3_cells_by_animal_tissue.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
colors={'47':'#4E79A7','48':'#F28E2B','49':'#59A14F'}
fig,ax=plt.subplots(figsize=(7,5))
for a in ('47','48','49'):
    values=[next(r['ultralong_percent'] for r in rows if r['animal']==a and r['tissue']==t) for t in ('IPP','JPP1')]
    ax.plot([0,1],values,color=colors[a],marker='o',linewidth=2.5,markersize=9)
ax.set_xticks([0,1],['IPP','JPP1'],fontweight='bold');ax.set_xlim(-.22,1.22);ax.set_ylim(bottom=0)
ax.set_ylabel('B cells with ultralong CDRH3 (%)',fontsize=12,fontweight='bold')
ax.set_title('Ultralong CDRH3 frequency by tissue',fontsize=16,fontweight='bold')
ax.grid(axis='y',alpha=.2);ax.spines[['top','right']].set_visible(False);ax.tick_params(labelsize=11,colors='black')
for tick in ax.get_yticklabels():tick.set_fontweight('bold')
handles=[Line2D([0],[0],color=colors[a],marker='o',lw=2.5,markersize=7,label=f'Animal {a}') for a in colors]
fig.legend(handles=handles,loc='lower center',ncol=3,frameon=False,prop={'weight':'bold','size':10},bbox_to_anchor=(.5,.01))
fig.tight_layout(rect=(0,.1,1,.96))
fig.savefig(out/'ultralong_cdrh3_cells_paired_by_animal.png',dpi=300,bbox_inches='tight')
fig.savefig(out/'ultralong_cdrh3_cells_paired_by_animal.pdf',bbox_inches='tight')
print(rows)
