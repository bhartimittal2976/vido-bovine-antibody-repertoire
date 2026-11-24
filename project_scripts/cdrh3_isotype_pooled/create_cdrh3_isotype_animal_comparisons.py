#!/usr/bin/env python3
"""Create animal-faceted CDRH3 length-by-isotype plots with replicates pooled."""
import sys as _style_sys
from pathlib import Path as _StylePath
_style_root = next(p for p in _StylePath(__file__).resolve().parents if (p / "cdrh3_color_style.py").exists())
_style_sys.path.insert(0, str(_style_root))
from cdrh3_color_style import save_figure
import csv
import sys
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np


SOURCE_DIR = Path(__file__).parent.parent / "cdrh3_pooled"
sys.path.insert(0, str(SOURCE_DIR))
import analyze_cdrh3_pooled as source


OUT = Path("/mnt/lustre/RDS-live/mittal/ephemeral/IMBIN_91_BSP250_wholerep_VIDO_23102024/analysis_09-12-2025/fastas4Clustering_ANALYSIS1-09-12-2025/new_factors/cdrh3_clustering/cdrh3_isotype_pooled/animal_split")
COMPARISONS = (
    ("PBMC_days", "PBMC CDRH3 length distribution by isotype and day", source.DAYS),
    ("CPP_vs_DPP1", "CPP versus DPP1 CDRH3 length distribution by isotype", ("CPP", "DPP1")),
    ("CPP_vs_DPP2", "CPP versus DPP2 CDRH3 length distribution by isotype", ("CPP", "DPP2")),
    ("DPP1_vs_DPP2", "DPP1 versus DPP2 CDRH3 length distribution by isotype", ("DPP1", "DPP2")),
    ("CPP_vs_DPP_pooled", "CPP versus pooled DPP1+DPP2 CDRH3 length distribution by isotype",
     ("CPP", "DPP pooled")),
    ("CPP_vs_CPPdofS", "CPP versus CPPdofS CDRH3 length distribution by isotype",
     ("CPP", "CPPdofS")),
    ("ILN_vs_JLN", "ILN versus JLN CDRH3 length distribution by isotype", ("ILN", "JLN")),
    ("D51_tissues", "D51 tissue CDRH3 length distribution by isotype", source.D51_TISSUES),
)


def counter_for(counts, animal, comparison, group):
    result = Counter()
    for (a, tissue, day, isotype, length), number in counts.items():
        if a != animal:
            continue
        if comparison == "PBMC_days":
            include = tissue == "PBMC" and day == group
        elif group == "DPP pooled":
            include = tissue in ("DPP1", "DPP2") and day == "D51"
        elif comparison == "CPP_vs_CPPdofS":
            expected_day = "D30" if group == "CPPdofS" else "D51"
            include = tissue == group and day == expected_day
        else:
            include = tissue == group and day == "D51"
        if include:
            result[(isotype, length)] += number
    return result


def stacked_by_animal(counts, observed_lengths, slug, title, groups):
    if slug == "CPP_vs_CPPdofS":
        groups = ("CPPdofS", "CPP")
        title = "CPP D30 versus CPP D51: CDRH3 length distribution by isotype"
    display = {"CPPdofS": "CPP D30", "CPP": "CPP D51"} if slug == "CPP_vs_CPPdofS" else {}
    rows, cols = len(source.ANIMALS), len(groups)
    fig, axes = plt.subplots(rows, cols, figsize=(5.2 * cols, 4.3 * rows),
                             squeeze=False, sharex=True, sharey=True)
    for row, animal in enumerate(source.ANIMALS):
        for column, group in enumerate(groups):
            ax = axes[row, column]
            counter = counter_for(counts, animal, slug, group)
            total = sum(counter.values())
            bottom = np.zeros(len(observed_lengths))
            for isotype in source.ISOTYPES:
                vector = np.asarray([
                    100 * counter[(isotype, length)] / total if total else 0
                    for length in observed_lengths
                ])
                ax.bar(observed_lengths, vector, bottom=bottom, width=0.9,
                       color=source.ISO_COLORS[isotype], label=isotype)
                bottom += vector
            ax.set_title(f"Animal {animal} — {display.get(group, group)}", fontsize=10, fontweight="bold")
            ax.grid(axis="y", alpha=0.18)
            ax.set_axisbelow(True)
            ax.set_xlabel("CDRH3 length (aa)", fontweight="bold", fontsize=9)
            if column == 0:
                ax.set_ylabel("Frequency of animal-group (%)", fontweight="bold", fontsize=9)
    handles = [plt.Rectangle((0, 0), 1, 1, color=source.ISO_COLORS[isotype])
               for isotype in source.ISOTYPES]
    fig.legend(handles, source.ISOTYPES, title="Isotype", loc="center left",
               bbox_to_anchor=(0.985, 0.5), frameon=False)
    fig.suptitle(f"{title} — split by animal", fontsize=17, fontweight="bold", y=0.995)
    fig.text(0.5, 0.97,
             "Replicates pooled; NoIso excluded; every animal-group independently normalized",
             ha="center", fontsize=10)
    fig.tight_layout(rect=(0, 0, 0.975, 0.945), h_pad=1.6, w_pad=1.0)
    save_figure(fig, OUT / f"cdrh3_isotype_pooled_{slug}_by_animal_stacked_bar.png",
                dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_table(counts, observed_lengths):
    with (OUT / "cdrh3_isotype_length_all_comparisons_by_animal.txt").open(
            "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(["comparison", "animal", "group", "isotype", "cdrh3_length_aa",
                         "raw_count", "animal_group_total_three_isotypes",
                         "percent_frequency_of_animal_group", "replicates",
                         "normalization_formula"])
        for slug, _title, groups in COMPARISONS:
            for animal in source.ANIMALS:
                for group in groups:
                    counter = counter_for(counts, animal, slug, group)
                    total = sum(counter.values())
                    for isotype in source.ISOTYPES:
                        for length in observed_lengths:
                            number = counter[(isotype, length)]
                            frequency = 100 * number / total if total else 0
                            writer.writerow([
                                slug, animal, group, isotype, length, number, total,
                                f"{frequency:.10f}", "a+b pooled",
                                "100 * raw_count / animal_group_total_three_isotypes",
                            ])


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    _lengths, iso_lengths, parsed, noiso = source.scan()
    observed_lengths = list(range(min(key[4] for key in iso_lengths),
                                  max(key[4] for key in iso_lengths) + 1))
    for slug, title, groups in COMPARISONS:
        stacked_by_animal(iso_lengths, observed_lengths, slug, title, groups)
    write_table(iso_lengths, observed_lengths)
    print(f"Total sequences={parsed:,}; three-isotype={parsed-noiso:,}; NoIso excluded={noiso:,}")
    print(f"Created {len(COMPARISONS)} figures and one TSV in {OUT}")


if __name__ == "__main__":
    main()
