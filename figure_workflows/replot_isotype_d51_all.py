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
  if r['comparison']!='D51_tissues':continue
  a=r['animal'];t=r['group'];d='D51';length=int(r['cdrh3_length_aa']);lengths.add(length)
  counts[(a,t,d,r['isotype'],length)]=int(r['raw_count'])
old=matplotlib.figure.Figure.savefig
def save(self,path,*args,**kw):
 self.set_size_inches(36,18)
 for text in self.findobj(match=Text):
  text.set_text(text.get_text().replace('CPP','IPP').replace('DPP','JPP'));text.set_fontsize(20);text.set_fontweight('bold')
 self._suptitle.set_fontsize(27);self._suptitle.set_y(.99)
 for t in self.texts:
  if t is not self._suptitle:t.set_fontsize(20);t.set_y(.94)
 for ax in self.axes:
  ax.set_xlabel('');ax.set_ylabel('');ax.title.set_fontsize(19)
  ax.set_xticks([0,20,40,60]);ax.tick_params(labelsize=18)
 self.supxlabel('CDRH3 length (aa)',fontsize=24,fontweight='bold',x=.35,y=.015)
 self.supylabel('Frequency of animal-group (%)',fontsize=24,fontweight='bold',x=.05)
 for legend in self.legends:
  legend.set_bbox_to_anchor((.66,.50), transform=self.transFigure);legend.get_title().set_fontsize(23)
  for t in legend.get_texts():t.set_fontsize(22);t.set_fontweight('bold')
 self.tight_layout(rect=(.05,.05,.64,.88),h_pad=2.0,w_pad=1.6)
 kw['bbox_extra_artists']=self.legends + self.texts
 return old(self,Path('/tmp')/Path(path).name,*args,**kw)
matplotlib.figure.Figure.savefig=save
mod.stacked_by_animal(counts,sorted(lengths),'D51_tissues','D51 tissue CDRH3 length distribution by isotype',mod.source.D51_TISSUES)
print('Generated figure',flush=True)
