import csv,sys,importlib.util
from pathlib import Path
from collections import Counter
import matplotlib
matplotlib.use('Agg')
import matplotlib.figure
from matplotlib.text import Text
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/cdrh3_isotype_pooled')
p=base/'create_cdrh3_isotype_animal_comparisons.py'
spec=importlib.util.spec_from_file_location('animal_comparisons',p);mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
counts=Counter();lengths=set()
with (base/'animal_split/cdrh3_isotype_length_all_comparisons_by_animal.txt').open() as f:
 for r in csv.DictReader(f,delimiter='\t'):
  if r['comparison']!='DPP1_vs_DPP2':continue
  a=r['animal'];t=r['group'];d='D51';length=int(r['cdrh3_length_aa']);lengths.add(length)
  counts[(a,t,d,r['isotype'],length)]=int(r['raw_count'])
old=matplotlib.figure.Figure.savefig
def save(self,path,*args,**kw):
 self.set_size_inches(19,16)
 for text in self.findobj(match=Text):
  text.set_text(text.get_text().replace('DPP', 'JPP'));text.set_fontsize(15);text.set_fontweight('bold')
 self._suptitle.set_fontsize(20);self._suptitle.set_y(.99)
 for t in self.texts:
  if t is not self._suptitle:t.set_y(.955)
 for legend in self.legends:
  legend.set_bbox_to_anchor((.63,.50));legend.get_title().set_fontsize(16)
  for t in legend.get_texts():t.set_fontsize(15);t.set_fontweight('bold')
 self.tight_layout(rect=(.01,.01,.60,.91),h_pad=2.0,w_pad=1.4)
 return old(self,Path('/tmp')/Path(path).name,*args,**kw)
matplotlib.figure.Figure.savefig=save
mod.stacked_by_animal(counts,sorted(lengths),'DPP1_vs_DPP2','DPP1 versus DPP2 CDRH3 length distribution by isotype',('DPP1','DPP2'))
print('Generated figure',flush=True)
