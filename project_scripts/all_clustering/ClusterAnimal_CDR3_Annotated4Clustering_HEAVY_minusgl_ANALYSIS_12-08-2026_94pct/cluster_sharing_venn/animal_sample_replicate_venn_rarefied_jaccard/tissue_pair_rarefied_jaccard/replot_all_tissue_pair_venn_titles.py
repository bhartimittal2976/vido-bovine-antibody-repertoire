#!/usr/bin/env python3
"""Apply the compact bold 23 pt scope title to all tissue-pair Venn plots."""
import csv
import shutil
from pathlib import Path
from replot_animal47_cpp_venn_title import draw

HERE = Path(__file__).resolve().parent


def main():
    with (HERE/'tissue_pair_rarefied_jaccard_similarity.txt').open() as handle:
        rows = list(csv.DictReader(handle, delimiter='\t'))
    assert len(rows) == 12
    for row in rows:
        scope = 'Overall' if row['scope']=='Overall' else f"Animal_{row['scope']}"
        name = (f"{scope}_{row['tissue_a']}_{row['timepoint_a']}_vs_"
                f"{row['tissue_b']}_{row['timepoint_b']}_rarefied_jaccard_venn.png")
        if name == 'Animal_47_CPP_D51_vs_CPPdofS_D30_rarefied_jaccard_venn.png':
            continue
        output = HERE/name
        assert output.is_file(), name
        backup = output.with_name(output.stem+'_before_title23.png')
        if not backup.exists():
            shutil.copy2(output, backup)
        for key in ('tissue_a_unique_clusters', 'tissue_b_unique_clusters', 'intersection_clusters'):
            row[key] = int(row[key])
        row['jaccard_similarity_percent'] = float(row['jaccard_similarity_percent'])
        draw(row, name)
        print(f'Updated {name}')


if __name__ == '__main__':
    main()
