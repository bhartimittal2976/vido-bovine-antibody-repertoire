exec(open('/tmp/relabel_ighv_remaining.py').read().split("for s in (")[0])
import csv,importlib
from collections import Counter
m=importlib.import_module('analyze_ighv_pooled_genes')
counts=Counter()
with (base/'pooled_ighv_counts_by_animal_tissue_timepoint.csv').open() as f:
 for r in csv.DictReader(f): counts[(r['animal'],r['tissue'],r['timepoint'],r['pooled_ighv_gene'])]=int(r['raw_count'])
with (base/'top10_pooled_IGHV_genes.txt').open() as f: genes=[r['Pooled_IGHV_gene'] for r in csv.DictReader(f,delimiter='\t')]
tissues=m.aggregate(counts,lambda k:k[1]);dpp=m.aggregate(counts,lambda k:'DPP pooled' if k[1] in ('DPP1','DPP2') else None)
d51=m.aggregate(counts,lambda k:k[1] if k[2]=='D51' and k[1] in m.D51_TISSUES else None);d51={t:d51[t] for t in m.D51_TISSUES}
for slug,groups,title,subtitle in [
 ('CPP_vs_DPP1',{x:tissues[x] for x in ('CPP','DPP1')},'CPP versus DPP1','Animals and replicates pooled'),
 ('CPP_vs_DPP2',{x:tissues[x] for x in ('CPP','DPP2')},'CPP versus DPP2','Animals and replicates pooled'),
 ('DPP1_vs_DPP2',{x:tissues[x] for x in ('DPP1','DPP2')},'DPP1 versus DPP2','Animals and replicates pooled'),
 ('CPP_vs_DPP_pooled',{'CPP':tissues['CPP'],'DPP pooled':dpp['DPP pooled']},'CPP versus pooled DPP1+DPP2','Animals and replicates pooled'),
 ('CPP_vs_CPPdofS',{x:tissues[x] for x in ('CPP','CPPdofS')},'CPP versus CPPdofS','CPP D51 versus CPPdofS D30; animals and replicates pooled'),
 ('D51_tissues',d51,'Pooled IGHV across D51 tissues','Animals and replicates pooled within tissue')]:
 for func,suffix,desc in [(m.grouped_plot,'','pooled IGHV gene usage'),(m.stacked_plot,'_stacked','pooled IGHV composition')]:
  name=f'pooled_IGHV_top10_{slug}{suffix}.png'
  func(groups,genes,f'{title} {desc}',name,subtitle)
  print(name,flush=True)
