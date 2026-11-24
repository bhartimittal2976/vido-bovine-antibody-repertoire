from pathlib import Path
from collections import Counter
import csv
import importlib.util
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.ticker import FuncFormatter

src=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/vido_sc/UL-SC')
stage=Path('/tmp/vido_ul_sc')
stage.mkdir(exist_ok=True)
original_save=Figure.savefig

def save(fig, path, *args, **kwargs):
    fig.canvas.draw()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            old = axis.get_major_formatter()
            axis.set_major_formatter(FuncFormatter(lambda value, pos, old=old: old(value, pos).replace('CPP','IPP').replace('DPP','JPP')))
    fig.canvas.draw()
    for t in fig.findobj(match=Text):
        t.set_text(t.get_text().replace('CPP','IPP').replace('DPP','JPP'))
        t.set_fontweight('bold')
    original_save(fig, path, *args, **kwargs)
Figure.savefig=save

def load(name):
    spec=importlib.util.spec_from_file_location(name,Path(__file__).with_name(name+'.py'))
    mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod)
    return mod

m=load('analyze_ul_sc')
def counts():
    all_counts,ul_counts=Counter(),Counter()
    with (src/'ul_sc_isotype_counts.csv').open() as f:
        for r in csv.DictReader(f):
            tissue={'scCPP':'CPP','scDPP1':'DPP'}[r['tissue']]
            key=(r['animal'],tissue,r['isotype'])
            all_counts[key]=int(r['all_sequences']);ul_counts[key]=int(r['ul_sequences'])
    return all_counts,ul_counts
m.OUT=stage;m.read_counts=counts;m.main()
for name in ['plot_ul_sc_fraction_by_animal_tissue','plot_ul_sc_length_distribution','plot_ul_sc_length_distribution_by_animal_tissue','plot_ul_sc_length_distribution_only_by_animal_tissue']:
    m=load(name)
    m.OUTPUT=stage/m.OUTPUT.name
    if name=='plot_ul_sc_fraction_by_animal_tissue':
        m.SOURCE=src/'ul_sc_CPP_vs_DPP1_length_distribution_by_animal_tissue.csv'
    else:
        m.SOURCE=src.parent/'Isotye-CDRH3/single_cell_isotype_CDRH3_counts_full_metadata.csv'
        m.DATA=stage/m.DATA.name
    m.main()
