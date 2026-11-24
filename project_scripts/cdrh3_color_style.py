"""Shared animal and isotype colors for CDRH3 plotting scripts."""
import re
import numpy as np
from matplotlib.colors import to_rgb
from matplotlib.text import Text
from matplotlib.patches import Patch
from matplotlib.container import BarContainer
ANIMAL_COLORS={'47':'#1F77B4','48':'#F28E2B','49':'#59A14F'}
CPP_DAY_COLORS={'CPP (D30)':'#C51B8A','CPP (D51)':'#6A3D9A'}
ISO_COLORS={'IgA':'#7A0177','IgG':'#C51B8A','IgM':'#F1B6DA'}
SHADES={'47':('#08519C','#1F77B4','#BDD7E7'),'48':('#A63603','#F28E2B','#FDD0A2'),'49':('#006D2C','#59A14F','#C7E9C0')}
def animal_in(text):
 m=re.search(r'\bAnimal\s*(47|48|49)\b',text,re.I)
 return m.group(1) if m else None

def shade(a,index,total):
 base=np.array(to_rgb(ANIMAL_COLORS[a]));t=0 if total<=1 else .65*index/(total-1)
 return base*(1-t)+t

def save_figure(fig,*args,**kwargs):
 animal_cpp = bool(args) and "cdrh3_pooled_CPP_vs_CPPdofS_by_animal" in str(args[0])
 neutral_cpp = bool(args) and "cdrh3_isotype_pooled_CPP_vs_CPPdofS" in str(args[0]) and "_by_animal" not in str(args[0])
 for text in fig.findobj(match=Text):
  a=animal_in(text.get_text())
  if a:text.set_color(ANIMAL_COLORS[a])
 fa=animal_in(fig._suptitle.get_text()) if fig._suptitle else None
 used=set();pooled=False;isotype=False
 for ax in fig.axes:
  a=None if neutral_cpp else animal_in(ax.get_title()) or fa
  day_colors = dict(zip(CPP_DAY_COLORS, (SHADES[a][2], SHADES[a][0]))) if animal_cpp and a else CPP_DAY_COLORS
  bars=[c for c in ax.containers if isinstance(c,BarContainer)]
  for j,c in enumerate(bars):
   label=c.get_label()
   if label in ISO_COLORS:
    isotype=True;color=SHADES[a][list(ISO_COLORS).index(label)] if a else ISO_COLORS[label]
    if a:used.add(a)
    else:pooled=True
   else:
    la=animal_in(label)
    color=day_colors[label] if label in CPP_DAY_COLORS else ANIMAL_COLORS[la] if la else shade(a,j,len(bars)) if a else None
   if color is not None:
    for patch in c.patches:patch.set_facecolor(color)
  for j,line in enumerate(ax.lines):
   la=animal_in(line.get_label());color=day_colors[line.get_label()] if line.get_label() in CPP_DAY_COLORS else ANIMAL_COLORS[la] if la else shade(a,j,len(ax.lines)) if a else None
   if color is not None:line.set_color(color)
  if a:
   for collection in ax.collections:collection.set_facecolor(ANIMAL_COLORS[a]);collection.set_edgecolor(ANIMAL_COLORS[a])
  if animal_cpp:
   ax.legend(title="Day", frameon=False, ncol=2)
  legend=ax.get_legend()
  if legend and not any(c.get_label() in ISO_COLORS for c in bars):
   title=legend.get_title().get_text();loc=legend._loc;ncols=getattr(legend,'_ncols',1)
   handles,labels=ax.get_legend_handles_labels()
   if handles:legend.remove();ax.legend(handles,labels,title=title,loc=loc,ncol=ncols,frameon=False)
 if isotype:
  handles=[];labels=[]
  if pooled:
   for iso,color in ISO_COLORS.items():handles.append(Patch(facecolor=color));labels.append(('Pooled · ' if used else '')+iso)
  for a in sorted(used):
   for iso,color in zip(ISO_COLORS,SHADES[a]):handles.append(Patch(facecolor=color));labels.append(a+' · '+iso)
  for legend in list(fig.legends):
   bbox=legend.get_bbox_to_anchor().transformed(fig.transFigure.inverted());loc=legend._loc;legend.remove()
   fig.legend(handles,labels,title='Animal · Isotype' if used else 'Isotype',loc=loc,bbox_to_anchor=(bbox.x0,bbox.y0),frameon=False,fontsize=9,ncol=3 if args and 'cdrh3_isotype_pooled_wrCPP_wrDPP1_stacked_1x2.png' in str(args[0]) else 1)
  for ax in fig.axes:
   if ax.get_legend():
    ax.get_legend().remove();ax.legend(handles,labels,title='Animal · Isotype' if used else 'Isotype',frameon=False,ncol=3,fontsize=9)
 fig.savefig(*args,**kwargs)
