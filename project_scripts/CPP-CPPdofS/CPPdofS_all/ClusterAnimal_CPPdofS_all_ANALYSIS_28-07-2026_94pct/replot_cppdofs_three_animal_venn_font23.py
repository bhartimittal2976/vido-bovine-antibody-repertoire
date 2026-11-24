"""Cluster sharing across animals; percentages use the cluster union."""
from pathlib import Path
from collections import Counter
import csv,re,hashlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn3_unweighted

HERE=Path(__file__).resolve().parent
SOURCE=HERE/'clustersizes_ALL_plusSingletons_CPPdofS_all_NewNumbering_clean_filtered'
ANIMALS=('47','48','49')
def main():
    with (HERE/'cppdofs_three_animal_cluster_sharing_venn.csv').open() as handle:
        regions=Counter({''.join(row[f'animal_{a}'] for a in ANIMALS): int(row['exclusive_region_clusters'])
                         for row in csv.DictReader(handle)})
    total=sum(regions.values())
    order=('100','010','110','001','101','011','111')
    totals=[sum(n for mask,n in regions.items() if mask[i]=='1') for i in range(3)]
    fig,ax=plt.subplots(figsize=(14,14))
    v=venn3_unweighted(subsets=tuple(regions[m] for m in order),
        set_labels=tuple(f'Animal {a}\n{n:,} clusters' for a,n in zip(ANIMALS,totals)),
        set_colors=('#1F77B4','#F28E2B','#59A14F'),alpha=.55,ax=ax)
    for mask in order:
        n=regions[mask];percent=100*n/total
        label=v.get_label_by_id(mask)
        if label:
            pct=f'{percent:.2f}%' if percent>=.01 or n==0 else '<0.01%'
            label.set_text(f'{n:,}\n({pct})')
            label.set_fontsize(23)
            label.set_fontweight('bold')
    ax.set_title('IPP (D30)',fontsize=23,fontweight='bold',pad=24)
    shared=sum(n for mask,n in regions.items() if mask.count('1')>=2)
    fig.text(.5,.09,f'{total:,} total clusters, including singletons\nReplicates pooled; shared by ≥2 animals: {shared:,} ({100*shared/total:.2f}%)',ha='center',va='bottom',fontsize=23)
    fig.text(.5,.015,'Region percentages use all distinct clusters as the denominator.\nCircle areas are schematic.',ha='center',va='bottom',fontsize=23)
    fig.subplots_adjust(bottom=.22,top=.93)
    from matplotlib.text import Text
    for label in fig.findobj(match=Text):
        label.set_fontsize(23)
        label.set_fontweight("bold")
    stem=HERE/'cppdofs_three_animal_cluster_sharing_venn'
    import shutil
    for ext in ('.png','.pdf'):
        original=stem.with_suffix(ext)
        backup=stem.with_name(stem.name+'_before_font23').with_suffix(ext)
        if original.exists() and not backup.exists(): shutil.copy2(original,backup)
    for ext in ('.png','.pdf'):fig.savefig(stem.with_suffix(ext),dpi=300,bbox_inches='tight')
    plt.close(fig)
    print('Updated IPP (D30) PNG and PDF; all labels bold 23 pt.')

if __name__=='__main__':main()
