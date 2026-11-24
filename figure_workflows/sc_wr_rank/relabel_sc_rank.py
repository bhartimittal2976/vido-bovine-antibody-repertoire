import importlib.util
from pathlib import Path
from matplotlib.figure import Figure
source=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/re-diversity/diversity_mixed_model_overlap/clonality_diagnostics/replot_sc_rank_abundance_font23.py')
spec=importlib.util.spec_from_file_location('source',source)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.OUT=Path('/tmp/vido_sc_rank')
m.core.DISPLAY[('sc','CPP')]='scIPP'
m.core.DISPLAY[('sc','DPP1')]='scJPP1'
save=Figure.savefig
def png_only(fig,path,*args,**kwargs):
    if Path(path).suffix=='.png':save(fig,path,*args,**kwargs)
Figure.savefig=png_only
m.main()
