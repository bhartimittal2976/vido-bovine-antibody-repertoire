from pathlib import Path
import runpy
import matplotlib
matplotlib.use('Agg')
from matplotlib.figure import Figure
from matplotlib.text import Text

stage = Path('/tmp/vido_venn_stage')
original_savefig = Figure.savefig

def save_png(fig, path, *args, **kwargs):
    path = Path(path)
    if path.suffix != '.png':
        return
    for label in fig.findobj(match=Text):
        label.set_text(label.get_text().replace('CPP', 'IPP').replace('DPP', 'JPP'))
        label.set_fontsize(25)
        label.set_fontweight('bold')
        label.set_color('black')
    original_savefig(fig, path, *args, **kwargs)

Figure.savefig = save_png
for script in ('replot_four_group_venn_font23.py', 'replot_sc_only_clusters_font23.py'):
    runpy.run_path(str(stage / script), run_name='__main__')
