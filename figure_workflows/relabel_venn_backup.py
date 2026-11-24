import csv,sys
from pathlib import Path
import matplotlib.text
base=Path('/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/all_clustering/ClusterAnimal_CDR3_Annotated4Clustering_HEAVY_minusgl_ANALYSIS_12-08-2026_94pct')
dir=base/'cluster_sharing_venn/animal_sample_replicate_venn_rarefied_jaccard/tissue_pair_rarefied_jaccard'
sys.path.insert(0,str(base))
import create_rarefied_tissue_pair_jaccard_venns as mod
out=Path('/tmp/tissue_venn_backups');out.mkdir(exist_ok=True);mod.OUT=out
old=matplotlib.text.Text.set_text
def text(self,t):
 if isinstance(t,str):t=t.replace('CPPdofS','IPP').replace('CPP','IPP').replace('DPP','JPP')
 return old(self,t)
matplotlib.text.Text.set_text=text
with (dir/'tissue_pair_rarefied_jaccard_similarity.txt').open() as f:rows=list(csv.DictReader(f,delimiter='\t'))
for row in rows:
 if row['tissue_a'] not in ('CPP','DPP1'):continue
 scope='Overall' if row['scope']=='Overall' else f"Animal_{row['scope']}"
 name=f"{scope}_{row['tissue_a']}_{row['timepoint_a']}_vs_{row['tissue_b']}_{row['timepoint_b']}_rarefied_jaccard_venn_before_title23.png"
 for key in ('tissue_a_unique_clusters','tissue_b_unique_clusters','intersection_clusters'):row[key]=int(row[key])
 row['jaccard_similarity_percent']=float(row['jaccard_similarity_percent'])
 mod.draw(row,name)
 print(name,flush=True)
