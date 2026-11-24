import runpy,sys
from pathlib import Path
import matplotlib.figure,matplotlib.text,shutil
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/replicate_comparison/diversity/targeted_pooled_replicate_comparisons')
out=Path('/tmp/targeted_relabel');out.mkdir(exist_ok=True)
origtext=matplotlib.text.Text.set_text;origsave=matplotlib.figure.Figure.savefig
def text(self,t):
 if isinstance(t,str): t=t.replace('CPPdofS','IPP').replace('CPP','IPP').replace('DPP','JPP')
 return origtext(self,t)
def save(self,path,*a,**kw):
 path=Path(path)
 if path.suffix=='.png': return origsave(self,out/path.name,*a,**kw)
matplotlib.text.Text.set_text=text
matplotlib.figure.Figure.savefig=save
shutil.copy2=lambda *a,**k:None
sys.path.insert(0,str(base))
for script in ['replot_cpp_diversity_dots_font23.py','replot_dpp_diversity_dots_font23.py','replot_cpp_rank_by_group_font23.py','replot_dpp_rank_by_group_font23.py']:
 runpy.run_path(str(base/script),run_name='__main__')
