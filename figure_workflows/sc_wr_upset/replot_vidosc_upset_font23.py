import csv,shutil
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import create_vidosc_only_cluster_upset_by_animal_tissue as source
HERE=Path(__file__).resolve().parent
s=(HERE/'create_vidosc_only_cluster_upset_by_animal_tissue.py').read_text()
f=s[s.index('def plot('):s.index('\ndef main():')]
f=f[:f.index('    with (HERE /')]
f=f.replace('figsize=(23, 12)','figsize=(40, 17)').replace('width_ratios=(4.2, 13)','width_ratios=(6, 30)').replace('height_ratios=(4.4, 5.4)','height_ratios=(5, 6)')
f=f.replace('fontsize=17','fontsize=23').replace('fontsize=6.5','fontsize=23').replace('fontsize=8','fontsize=23').replace('fontsize=7','fontsize=23')
a=f.index('    for index, value in enumerate(values):');b=f.index('    sizes = ',a)
f=f[:a]+'''    ax_top.set_ylim(0,max(values)*1.08)
    for index,value in enumerate(values):
        inside=value>=500
        ax_top.annotate(f'{value:,}',(index,value),xytext=(0,-12 if inside else 6),
                        textcoords='offset points',ha='center',va='top' if inside else 'bottom',
                        rotation=90,fontsize=23,fontweight='bold',color='white' if inside else 'black')
'''+f[b:]
f=f.replace('    ax_size.grid(', '    ax_size.set_xlim(0,max(sizes)*1.25)\n    ax_size.set_xticks([0,3000,6000,9000])\n    ax_size.grid(')
f=f.replace('    fig.savefig(', '''    fig.canvas.draw()
    for text in fig.findobj(match=Text):text.set_fontsize(23);text.set_fontweight('bold')
    fig.canvas.draw()
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' for t in fig.findobj(match=Text) if t.get_text())
    fig.savefig(''')
f=f.replace('    plt.close(fig)', '''    fig.savefig(HERE/'vidosc_containing_clusters_upset_by_animal_tissue_top50.pdf',bbox_inches='tight')
    plt.close(fig)''')
ns=dict(vars(source));ns['HERE']=HERE;ns['Text']=Text
exec(f,ns)
with (HERE/'vidosc_containing_clusters_upset_by_animal_tissue_top50_intersections.csv').open() as handle:
 intersections={sum(1<<source.INDEX[name] for name in r['sets'].split(';')):int(r['cluster_count']) for r in csv.DictReader(handle)}
with (HERE/'vidosc_containing_cluster_set_summary.csv').open() as handle:
 sizes={r['set']:int(r['clusters_present']) for r in csv.DictReader(handle)}
p=HERE/'vidosc_containing_clusters_upset_by_animal_tissue_top50.png'
b=p.with_name(p.stem+'_before_font23.png')
if not b.exists():shutil.copy2(p,b)
ns['plot'](intersections,sizes)
print('Updated PNG and PDF with bold 23 pt text.')
