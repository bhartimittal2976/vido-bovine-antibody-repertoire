from pathlib import Path
import shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.text import Text
import analyze_sc_wr_pooled_diversity as source
HERE=Path(__file__).resolve().parent
text=(HERE/'analyze_sc_wr_pooled_diversity.py').read_text()
function=text[text.index('def plot_comparison('):text.index('\ndef main():')]
function=function.replace('plt.subplots(1, 3, figsize=(17, 6.5))','plt.subplots(1, 2, figsize=(21, 10))')
function=function.replace('x = np.arange(2)', 'x = np.array([0., .55])')
function=function.replace('        ax.set_xticks(x,', '        ax.set_xlim(-.4, .95)\n        ax.set_xticks(x,')
function=function.replace('_paired_diversity.png','_paired_diversity_without_richness.png')
a=function.index('    fig.legend(');b=function.index('    fig.suptitle',a)
function=function[:a]+'''    fig.legend(handles, labels, loc="lower center", ncol=3,
               bbox_to_anchor=(.5,.045),frameon=False,prop={"size":23,"weight":"bold"})
'''+function[b:]
function=function.replace('fontsize=13','fontsize=23').replace('fontsize=17','fontsize=23').replace('fontsize=10','fontsize=23')
function=function.replace('    fig.tight_layout(rect=(0, .045, .91, .88))','''    from matplotlib.text import Text
    fig.canvas.draw()
    for t in fig.findobj(match=Text):t.set_fontsize(23);t.set_fontweight('bold')
    fig.tight_layout(rect=(0,.17,1,.87),pad=.8,w_pad=3)
    fig.canvas.draw()
    assert all(t.get_fontsize()==23 and t.get_fontweight()=='bold' for t in fig.findobj(match=Text) if t.get_text())''')
function=function.replace('    plt.close(fig)', '''    fig.savefig(HERE / f"{output_slug or slug}_paired_diversity_without_richness.pdf", bbox_inches="tight")
    plt.close(fig)''')
source.DISPLAY = {k: v.replace('CPP', 'IPP').replace('DPP', 'JPP') for k, v in source.DISPLAY.items()}
namespace=dict(vars(source));namespace['METRICS']=('Shannon','Simpson');namespace['HERE']=HERE
exec(function,namespace)
frame=source.pd.read_csv(HERE/'sc_wr_pooled_replicates_diversity_by_animal_tissue.csv',dtype={'animal':str})
tests=source.pd.read_csv(HERE/'sc_wr_pooled_replicates_paired_Wilcoxon_tests.csv')
output=HERE/'tissue_within_sc_paired_diversity_without_richness.png'
backup=output.with_name(output.stem+'_before_font23.png')
if not backup.exists():shutil.copy2(output,backup)
namespace['plot_comparison'](frame,tests,'tissue_within_sc',('sc','CPP'),('sc','DPP1'),int(frame.rarefaction_depth.iloc[0]))
print('Updated PNG and PDF; all text bold 23 pt, legend below axes.')
