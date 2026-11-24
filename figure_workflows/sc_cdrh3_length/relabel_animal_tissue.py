from pathlib import Path
from collections import Counter, defaultdict
import csv
import importlib.util

source = Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/vido_sc/CDRH3')
spec = importlib.util.spec_from_file_location('original', Path(__file__).with_name('analyze_single_cell_CDRH3_length.py'))
m = importlib.util.module_from_spec(spec)
spec.loader.exec_module(m)
m.OUT = Path('/tmp/vido_cdrh3')
data = defaultdict(Counter)
with (source / 'single_cell_CDRH3_length_frequency_animal_tissue.csv').open() as f:
    for row in csv.DictReader(f):
        data[(row['animal'],row['tissue'])][int(row['cdrh3_length_aa'])] = int(row['raw_count'])
with (source / 'single_cell_CDRH3_length_frequency_overall.csv').open() as f:
    lengths = [int(row['cdrh3_length_aa']) for row in csv.DictReader(f)]
order = [(a,t) for a in m.ANIMALS for t in m.TISSUES]
titles = [f"Animal {a}, {'scJPP1' if t == 'DPP2' else 'scIPP'}" for a,t in order]
from matplotlib.figure import Figure
original_supxlabel = Figure.supxlabel
def closer_supxlabel(self, text, **kwargs):
    kwargs['y'] = 0.025
    return original_supxlabel(self, text, **kwargs)
Figure.supxlabel = closer_supxlabel
m.facet_plot(data, order, titles, (3,2), 'Single-cell CDRH3 length frequency by animal and tissue', 'single_cell_CDRH3_length_frequency_by_animal_tissue_3x2.png', (min(lengths)-.8,max(lengths)+.8))
