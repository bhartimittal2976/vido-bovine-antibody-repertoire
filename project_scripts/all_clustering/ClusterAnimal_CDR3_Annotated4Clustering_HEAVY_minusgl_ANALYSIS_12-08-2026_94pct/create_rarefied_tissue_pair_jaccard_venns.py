#!/usr/bin/env python3
"""Rarefied Jaccard Venns for selected tissue pairs, overall and by animal."""

import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib_venn import venn2
import numpy as np

import create_rarefied_animal_sample_replicate_venns as source


HERE = Path(str(Path(__file__).absolute().parent).replace(
    "/mnt/lustre/RDS-ephemeral/mittal/", "/mnt/lustre/RDS-live/mittal/ephemeral/", 1
))
OUT = (HERE / "cluster_sharing_venn" /
       "animal_sample_replicate_venn_rarefied_jaccard" /
       "tissue_pair_rarefied_jaccard")
COMPARISONS = (
    ("DPP1", "D51", "DPP2", "D51"),
    ("ILN", "D51", "JLN", "D51"),
    ("CPP", "D51", "CPPdofS", "D30"),
)
SCOPES = ("Overall", "47", "48", "49")
COLORS = ("#B9DDEB", "#FAD2B8")
BASE_SEED = 20260828


def pooled_ids(reads, animals, tissue, day):
    arrays = []
    for animal in animals:
        for replicate in ("a", "b"):
            raw = reads[(animal, tissue, day, replicate)]
            arrays.append(np.frombuffer(raw, dtype=np.uint32))
    return np.concatenate(arrays) if len(arrays) > 1 else arrays[0]


def rarefied_set(read_ids, depth, seed):
    if depth == len(read_ids):
        selected = read_ids
    else:
        rng = np.random.default_rng(seed)
        selected = read_ids[rng.choice(len(read_ids), size=depth, replace=False)]
    return set(np.unique(selected).tolist())


def calculate(reads, scope, comparison_index):
    tissue_a, day_a, tissue_b, day_b = COMPARISONS[comparison_index]
    animals = source.ANIMALS if scope == "Overall" else (scope,)
    ids_a = pooled_ids(reads, animals, tissue_a, day_a)
    ids_b = pooled_ids(reads, animals, tissue_b, day_b)
    depth = min(len(ids_a), len(ids_b))
    scope_index = SCOPES.index(scope)
    seed_a = BASE_SEED + comparison_index * 100 + scope_index * 10
    seed_b = seed_a + 1
    set_a = rarefied_set(ids_a, depth, seed_a)
    set_b = rarefied_set(ids_b, depth, seed_b)
    a_only = len(set_a - set_b)
    b_only = len(set_b - set_a)
    shared = len(set_a & set_b)
    union = len(set_a | set_b)
    jaccard = shared / union if union else 0.0
    return {
        "scope": scope, "tissue_a": tissue_a, "timepoint_a": day_a,
        "tissue_b": tissue_b, "timepoint_b": day_b,
        "tissue_a_original_reads": len(ids_a),
        "tissue_b_original_reads": len(ids_b),
        "rarefaction_depth_reads": depth, "seed_a": seed_a, "seed_b": seed_b,
        "tissue_a_clusters_after_rarefaction": len(set_a),
        "tissue_b_clusters_after_rarefaction": len(set_b),
        "tissue_a_unique_clusters": a_only, "tissue_b_unique_clusters": b_only,
        "intersection_clusters": shared, "union_clusters": union,
        "jaccard_similarity": jaccard,
        "jaccard_similarity_percent": 100 * jaccard,
    }


def draw(row, filename):
    if row["tissue_a"] == "CPP" and row["tissue_b"] == "CPPdofS":
        original = row
        row = dict(row)
        for a, b in (("tissue_a", "tissue_b"), ("timepoint_a", "timepoint_b"), ("tissue_a_unique_clusters", "tissue_b_unique_clusters")):
            row[a], row[b] = original[b], original[a]
    display = {"CPP": "CPP D51", "CPPdofS": "CPP D30"}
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
    fig.suptitle(f"{scope_title}: Clone sharing between tissues",
                 fontsize=16, fontweight="bold", y=0.98)
    ax.set_title(f'{label_a} versus {label_b}' if row["tissue_a"] in ("CPP", "CPPdofS") else f'{row["tissue_a"]} versus {row["tissue_b"]}',
                 fontsize=13, fontweight="bold", pad=6)
    ax.text(0.5, 0.055,
            f'Jaccard similarity = {row["jaccard_similarity_percent"]:.2f}%',
            transform=ax.transAxes, ha="center", va="center",
            fontsize=12, fontweight="bold")
    fig.text(0.5, 0.025, "Replicates pooled; libraries depth-matched by rarefaction",
             ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0.05, 1, 0.93))
    fig.savefig(OUT / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def write_tables(rows):
    result_columns = list(rows[0])
    with (OUT / "tissue_pair_rarefied_jaccard_similarity.txt").open(
            "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=result_columns,
                                delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    with (OUT / "tissue_pair_rarefaction_normalization_factors.txt").open(
            "w", newline="") as handle:
        fields = ["scope", "tissue_a", "timepoint_a", "tissue_b", "timepoint_b",
                  "tissue_a_original_reads", "tissue_b_original_reads",
                  "rarefaction_depth_reads", "sampling", "base_seed", "seed_a",
                  "seed_b", "replicate_handling", "animal_handling", "presence_rule",
                  "jaccard_formula"]
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t",
                                lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({
                **{key: row[key] for key in fields if key in row},
                "sampling": "without replacement", "base_seed": BASE_SEED,
                "replicate_handling": "replicates a and b pooled before rarefaction",
                "animal_handling": ("animals 47,48,49 pooled before rarefaction"
                                    if row["scope"] == "Overall"
                                    else "single animal comparison"),
                "presence_rule": "cluster count after rarefaction > 0",
                "jaccard_formula": "intersection_clusters / union_clusters",
            })

    with (OUT / "README.txt").open("w") as handle:
        handle.write(
            "Comparisons: DPP1 D51 vs DPP2 D51; ILN D51 vs JLN D51; "
            "CPP D51 vs CPPdofS D30.\n"
            "Scopes: Overall (Animals 47-49 pooled) and Animals 47, 48, 49 separately.\n"
            "Within every tissue and scope, replicates a and b were pooled first. "
            "The two resulting libraries were independently rarefied without replacement "
            "to D = min(total reads in tissue A, total reads in tissue B). Cluster presence "
            "was defined as at least one sampled read after rarefaction. Jaccard similarity "
            "was calculated as intersection clusters / union clusters. Venn values are "
            "cluster counts after rarefaction. Seeds and normalization depths are reported "
            "in tissue_pair_rarefaction_normalization_factors.txt.\n"
        )


def main():
    clusters, reads = source.collect_reads()
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for comparison_index, (tissue_a, day_a, tissue_b, day_b) in enumerate(COMPARISONS):
        for scope in SCOPES:
            row = calculate(reads, scope, comparison_index)
            rows.append(row)
            scope_slug = "Overall" if scope == "Overall" else f"Animal_{scope}"
            filename = (f"{scope_slug}_{tissue_a}_{day_a}_vs_{tissue_b}_{day_b}_"
                        "rarefied_jaccard_venn.png")
            draw(row, filename)
    write_tables(rows)
    print(f"Scanned {clusters:,} clusters; created {len(rows)} Venns in {OUT}")


if __name__ == "__main__":
    main()
