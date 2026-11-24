from pathlib import Path
import runpy,sys
import matplotlib.figure,matplotlib.text
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/IGHV_pooled')
out=Path('/tmp/ighv_remaining');out.mkdir(exist_ok=True)
oldtext=matplotlib.text.Text.set_text;oldsave=matplotlib.figure.Figure.savefig
def settext(self,t):
 if isinstance(t,str):t=t.replace('CPPdofS','IPP').replace('CPP','IPP').replace('DPP','JPP')
 return oldtext(self,t)
def save(self,path,*args,**kwargs):
 path=Path(path)
 if any(x in path.name for x in ('CPP','DPP','D51_tissues')):return oldsave(self,out/path.name,*args,**kwargs)
matplotlib.text.Text.set_text=settext;matplotlib.figure.Figure.savefig=save
sys.path.insert(0,str(base))
for s in ('create_missing_animal_comparisons.py','create_wrCPP_wrDPP1_IGHV_pie_grid.py'):
 runpy.run_path(str(base/s),run_name='__main__')
