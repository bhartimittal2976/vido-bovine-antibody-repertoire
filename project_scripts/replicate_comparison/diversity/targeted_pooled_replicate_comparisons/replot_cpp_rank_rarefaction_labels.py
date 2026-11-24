from pathlib import Path
import sys,csv,gzip
from collections import defaultdict
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent))
import add_pooled_clonotype_diagnostics as m
prefix='CPP_vs_CPPdofS'
rename={'CPPdofS D30':'CPP D30','CPP D51':'CPP D51'}
data=defaultdict(dict)
for kind,filename,xcol,ycol in [('rank',prefix+'_rank_abundance.csv.gz','rank','relative_abundance'),('rarefaction',prefix+'_rarefaction_curves.csv','depth','expected_richness')]:
    arrays=defaultdict(lambda:([],[]))
    opener=gzip.open if filename.endswith('.gz') else open
    with opener(HERE/filename,'rt') as f:
        for r in csv.DictReader(f):
            x,y=arrays[(r['animal'],rename[r['group']])]
            x.append(int(r[xcol]));y.append(float(r[ycol]))
    for key,(x,y) in arrays.items():
        data[key][kind]=(np.asarray(x),np.asarray(y))
depth=max(int(v['rarefaction'][0].max()) for v in data.values())
m.COLORS={'47':'#1F77B4','48':'#F28E2B','49':'#59A14F'}
original_save=m.save
def save(fig,out,name,title):
    day_colors={'CPP D30':'#C51B8A','CPP D51':'#6A3D9A'}
    shades={'47':('#9ECAE1','#08519C'),'48':('#FDBE85','#A63603'),'49':('#A1D99B','#006D2C')}
    for ax in fig.axes:
        if ax.get_title().startswith('Animal '):
            animal=ax.get_title().split()[-1]
            day_colors=dict(zip(('CPP D30','CPP D51'),shades[animal]))
        for line in ax.lines:
            if line.get_label() in day_colors:
                line.set_color(day_colors[line.get_label()])
        if ax.get_title().startswith('Animal '):
            animal=ax.get_title().split()[-1]
            ax.title.set_color(m.COLORS[animal])
        if ax.get_legend():
            ax.legend(frameon=False,fontsize=9)
    original_save(fig,out,name,title.replace('CPP vs CPPdofS','CPP D30 versus CPP D51'))
m.save=save
for by_animal in (False,True):
    for kind in ('rank','rarefaction'):
        m.curve_plot(data,['CPP D30','CPP D51'],HERE,prefix,kind,by_animal,depth)
print('Updated four curves in PNG and PDF; source data unchanged.')
