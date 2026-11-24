from pathlib import Path
import importlib.util,csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
src=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/ClusterAnimal_merged_sc_wr_clus_ANALYSIS_29-07-2025_94pct/sc_vs_whole_repertoire_venn')
spec=importlib.util.spec_from_file_location('original',Path(__file__).with_name('plot_wr_vs_vidosc_by_animal_colors.py'))
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
with (src/'sc_vs_whole_repertoire_venn_counts.csv').open() as f:
    rows={row['comparison']:row for row in csv.DictReader(f)}
fig,axes=plt.subplots(1,3,figsize=(17,5.8))
for ax,animal in zip(axes,m.ANIMALS):m.draw(ax,animal,rows[f'Animal {animal} | both tissues'])
fig.suptitle('CDRH3 cluster sharing by animal',fontsize=17,fontweight='bold')
fig.tight_layout(rect=(0,0,1,.94))
for text in fig.findobj(match=Text):
    text.set_text(text.get_text().replace('CPP','IPP').replace('DPP','JPP').replace(' (vidosc)',''))
    text.set_fontweight('bold')
fig.savefig('/tmp/vido_wr_venn/WR_vs_vidosc_Venn_by_animal_both_tissues.png',dpi=300,bbox_inches='tight')
