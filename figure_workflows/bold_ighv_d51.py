exec(open('/tmp/relabel_ighv_remaining.py').read().split("for s in (")[0])
import csv, importlib
from collections import Counter
from matplotlib.text import Text
m=importlib.import_module('analyze_ighv_pooled_genes')
counts=Counter()
with (base/'pooled_ighv_counts_by_animal_tissue_timepoint.csv').open() as f:
 for r in csv.DictReader(f):counts[(r['animal'],r['tissue'],r['timepoint'],r['pooled_ighv_gene'])]=int(r['raw_count'])
with (base/'top10_pooled_IGHV_genes.txt').open() as f:genes=[r['Pooled_IGHV_gene'] for r in csv.DictReader(f,delimiter='\t')]
tissues=m.aggregate(counts,lambda k:k[1])
def save_bold(self,path,*args,**kwargs):
 for t in self.findobj(match=Text):
  t.set_color('black');t.set_fontweight('bold');t.set_fontsize(16)
 self._suptitle.set_fontsize(20);self._suptitle.set_y(.99)
 for t in self.texts:
  if t is not self._suptitle:t.set_y(.92)
 self.tight_layout(rect=(0,0,1,.84))
 return oldsave(self,out/Path(path).name,*args,**kwargs)
matplotlib.figure.Figure.savefig=save_bold
d51=m.aggregate(counts,lambda k:k[1] if k[2]=='D51' and k[1] in m.D51_TISSUES else None)
groups={k:d51[k] for k in m.D51_TISSUES}
m.grouped_plot(groups,genes,'Pooled IGHV gene usage across D51 tissues','pooled_IGHV_top10_D51_tissues.png','Animals and replicates pooled within tissue')
