from pathlib import Path
import importlib.util
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
from matplotlib.text import Text

folder=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/vido_sc/Isotye-CDRH3')
spec=importlib.util.spec_from_file_location('source',Path(__file__).with_name('create_single_cell_isotype_CDRH3_animal_tissue_stacked.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
m.SOURCE=folder/'single_cell_isotype_CDRH3_length_frequency_animal_tissue.csv'
m.OUTPUT=Path('/tmp/vido_isotype/single_cell_isotype_CDRH3_length_by_animal_tissue_stacked_3x2.png')
m.TISSUE_NAMES={'CPP':'scIPP','DPP':'scJPP1'}
original=Figure.savefig
def save(fig,*args,**kwargs):
    fig.canvas.draw()
    for label in fig.findobj(match=Text): label.set_fontweight('bold')
    original(fig,*args,**kwargs)
Figure.savefig=save
m.main()
