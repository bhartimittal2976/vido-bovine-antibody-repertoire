from pathlib import Path
import runpy
stage=Path('/tmp/vido_upset')
p=stage/'create_vidosc_only_cluster_upset_by_animal_tissue.py'
s=p.read_text()
s=s.replace('ax_size.set_yticks(y, SETS, fontweight="bold")','ax_size.set_yticks(y, [name.replace("CPP", "IPP").replace("DPP", "JPP") for name in SETS], fontweight="bold")')
s=s.replace('ax_matrix.set_yticks(y, SETS, fontweight="bold")','ax_matrix.set_yticks(y, [name.replace("CPP", "IPP").replace("DPP", "JPP") for name in SETS], fontweight="bold")')
s=s.replace('                     fontsize=17, fontweight="bold")','                     fontsize=17, fontweight="bold", pad=32)')
p.write_text(s)
import sys
sys.path.insert(0,str(stage))
runpy.run_path(str(stage/'replot_vidosc_upset_font23.py'),run_name='__main__')
