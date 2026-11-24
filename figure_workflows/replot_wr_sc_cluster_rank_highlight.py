"""Replot WR/SC cluster ranks from the saved per-cluster table."""
from pathlib import Path
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, LogFormatterMathtext
BASE = Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_ivis/fastas4Clustering_ANALYSIS_18-07-2025/sc_wr_clustering/ClusterAnimal_merged_sc_wr_clus_ANALYSIS_29-07-2025_94pct/cluster_profile')
OUTPUT = Path('/tmp/wr_sc_all_cluster_rank_abundance_sc_highlight.png')
def main():
    data = pd.read_csv(BASE/'wr_sc_all_cluster_rank_abundance_sc_highlight.csv.gz', usecols=['rank','sequence_frequency_percent','contains_sc'])
    mask = data['contains_sc'].astype(bool)
    fig, ax = plt.subplots(figsize=(15, 10))
    ax.plot(data['rank'], data['sequence_frequency_percent'], color='#C51B8A', lw=1.8, label='All WR + SC clusters', zorder=2)
    ax.scatter(data.loc[mask,'rank'], data.loc[mask,'sequence_frequency_percent'], s=13, color='#222222', edgecolors='none', label='Clusters containing single-cell sequences', zorder=3, rasterized=True)
    ax.set(xscale='log', yscale='log', xlim=(1, len(data)*1.04), xlabel='Cluster rank (most to least abundant)', ylabel='Sequence frequency (%)')
    for axis in (ax.xaxis, ax.yaxis):
        axis.set_major_locator(LogLocator(base=10,numticks=10)); axis.set_major_formatter(LogFormatterMathtext(base=10))
    ax.grid(which='major',alpha=.2); ax.spines[['top','right']].set_visible(False)
    ax.legend(frameon=False,loc='upper right',prop={'size':15,'weight':'bold'})
    for t in ax.get_xticklabels()+ax.get_yticklabels():t.set_fontsize(15);t.set_fontweight('bold');t.set_color('black')
    for t in (ax.xaxis.label,ax.yaxis.label):t.set_fontsize(16);t.set_fontweight('bold');t.set_color('black')
    fig.suptitle('WR + single-cell clustering: rank–abundance',fontsize=21,fontweight='bold',color='black',y=.985)
    fig.text(.5,.93,f'{len(data):,} clusters including singletons; {int(mask.sum()):,} contain single-cell sequences',ha='center',fontsize=16,fontweight='bold',color='black')
    fig.text(.5,.02,'Rank and frequency use total WR + SC sequence counts. Equal-size clusters retain input order.',ha='center',fontsize=14,fontweight='bold',color='black')
    fig.tight_layout(rect=(0,.055,1,.89));fig.savefig(OUTPUT,dpi=300,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main()
