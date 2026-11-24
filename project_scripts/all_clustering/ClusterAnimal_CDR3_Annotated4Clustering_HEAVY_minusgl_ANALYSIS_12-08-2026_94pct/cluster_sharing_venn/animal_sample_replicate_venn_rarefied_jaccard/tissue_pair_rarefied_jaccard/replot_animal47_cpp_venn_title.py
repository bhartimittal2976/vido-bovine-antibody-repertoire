#!/usr/bin/env python3
"""Replot Animal 47 CPP Venn from saved results, retaining only its 23 pt top label."""
import csv
from pathlib import Path
import shutil
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib_venn import venn2
OUT = Path(__file__).resolve().parent
COLORS = ('#B9DDEB', '#FAD2B8')

def draw(row, filename):
    if row["tissue_a"] == "CPP" and row["tissue_b"] == "CPPdofS":
        original = row
        row = dict(row)
        for a, b in (("tissue_a", "tissue_b"), ("timepoint_a", "timepoint_b"), ("tissue_a_unique_clusters", "tissue_b_unique_clusters")):
            row[a], row[b] = original[b], original[a]
    display = {"CPP": "IPP D51", "CPPdofS": "IPP D30", "DPP1": "JPP1 D51", "DPP2": "JPP2 D51"}
    label_a = display.get(row["tissue_a"], f'{row["tissue_a"]} {row["timepoint_a"]}')
    label_b = display.get(row["tissue_b"], f'{row["tissue_b"]} {row["timepoint_b"]}')
    fig, ax = plt.subplots(figsize=(8.5, 7.2))
    venn = venn2(
        subsets=(row["tissue_a_unique_clusters"], row["tissue_b_unique_clusters"],
                 row["intersection_clusters"]),
        set_labels=(label_a, label_b),
        set_colors=COLORS, alpha=0.72, ax=ax,
    )
    for region, key in (("10", "tissue_a_unique_clusters"),
                        ("01", "tissue_b_unique_clusters"),
                        ("11", "intersection_clusters")):
        label = venn.get_label_by_id(region)
        if label:
            label.set_text(f'{row[key]:,}')
            label.set_fontsize(13)
            label.set_fontweight("bold")
    for label in venn.set_labels or []:
        if label:
            label.set_fontsize(12)
            label.set_fontweight("bold")
    scope_title = "Overall" if row["scope"] == "Overall" else f'Animal {row["scope"]}'
    ax.set_title(scope_title, fontsize=23, fontweight="bold", y=0.93, pad=4)
    ax.text(0.5, 0.055,
            f'Jaccard similarity = {row["jaccard_similarity_percent"]:.2f}%',
            transform=ax.transAxes, ha="center", va="center",
            fontsize=12, fontweight="bold")
    fig.text(0.5, 0.025, "Replicates pooled; libraries depth-matched by rarefaction",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(OUT / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


if __name__ == '__main__':
    with (OUT/'tissue_pair_rarefied_jaccard_similarity.txt').open() as handle:
        row = next(r for r in csv.DictReader(handle, delimiter='\t')
                   if r['scope']=='47' and r['tissue_a']=='CPP' and r['tissue_b']=='CPPdofS')
    for key in ('tissue_a_unique_clusters', 'tissue_b_unique_clusters', 'intersection_clusters'):
        row[key] = int(row[key])
    row['jaccard_similarity_percent'] = float(row['jaccard_similarity_percent'])
    name = 'Animal_47_CPP_D51_vs_CPPdofS_D30_rarefied_jaccard_venn.png'
    backup = OUT/name.replace('.png', '_before_title23.png')
    if not backup.exists():
        shutil.copy2(OUT/name, backup)
    draw(row, name)
    print('Updated Animal 47 Venn title to bold 23 pt; removed other top labels.')
