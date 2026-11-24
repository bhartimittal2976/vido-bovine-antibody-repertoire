#!/usr/bin/env python3
"""Compare exact-CDRH3 diversity between sc/wr and CPP/DPP1 in three animals."""
import os
import re
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon

HERE = Path(os.environ.get("SC_WR_DIVERSITY_RESULTS", Path(__file__).parent))
FASTA = HERE / "merged_sc_wr_clus.fasta"
ANIMALS = ("47", "48", "49")
PLATFORMS = ("sc", "wr")
TISSUES = ("CPP", "DPP1")
REPEATS = 100
SEED = 20260908
ANIMAL_COLORS = {"47": "#F28E2B", "48": "#59A14F", "49": "#4E79A7"}
DISPLAY = {("sc", "CPP"): "scCPP", ("sc", "DPP1"): "scDPP1",
           ("wr", "CPP"): "wrCPP", ("wr", "DPP1"): "wrDPP1"}
SC_RX = re.compile(r"-(?P<rep>[12])-(?P<animal>47|48|49)_(?P<tissue>cpp|dpp)_vidosc$", re.I)
WR_RX = re.compile(
    r"_Animal-(?:[^_]*-)?(?P<animal>47|48|49)_Timepoint-(?P<day>[^_]+)_"
    r"Replicate-(?P<rep>[ab])_Tissue-(?P<tissue>[^_]+)_", re.I)
METRICS = ("Richness", "Shannon", "Simpson")
COMPARISONS = (
    ("platform_within_CPP", ("sc", "CPP"), ("wr", "CPP")),
    ("platform_within_DPP1", ("sc", "DPP1"), ("wr", "DPP1")),
    ("tissue_within_sc", ("sc", "CPP"), ("sc", "DPP1")),
    ("tissue_within_wr", ("wr", "CPP"), ("wr", "DPP1")),
)


def classify(header):
    match = SC_RX.search(header)
    if match:
        tissue = "CPP" if match.group("tissue").lower() == "cpp" else "DPP1"
        return "sc", match.group("animal"), tissue, match.group("rep")
    match = WR_RX.search(header)
    if match:
        if match.group("day").upper() != "D51":
            return None
        tissue = match.group("tissue").upper()
        if tissue not in TISSUES:
            return None
        return "wr", match.group("animal"), tissue, match.group("rep").lower()
    return None


def read_fasta():
    libraries = defaultdict(Counter)
    stats = Counter()
    header, sequence = None, []

    def finish():
        if header is None:
            return
        seq = "".join(sequence).upper()
        group = classify(header)
        if group is None:
            stats["out_of_scope_or_unparsed"] += 1
        elif not seq:
            stats["empty"] += 1
        else:
            platform, animal, tissue, replicate = group
            libraries[(platform, animal, tissue, replicate)][seq] += 1
            stats[f"included_{platform}"] += 1

    with FASTA.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                finish()
                header, sequence = line[1:], []
            elif line:
                sequence.append(line)
        finish()
    return libraries, stats


def diversity(counts):
    abundance = np.fromiter(counts.values(), dtype=float)
    abundance = abundance[abundance > 0]
    p = abundance / abundance.sum()
    return len(abundance), -(p*np.log(p)).sum(), 1-np.square(p).sum()


def rarefy(counts, depth, rng):
    abundance = np.fromiter(counts.values(), dtype=np.int64)
    results = []
    for _ in range(REPEATS):
        draw = rng.multivariate_hypergeometric(abundance, depth)
        draw = draw[draw > 0]
        p = draw/depth
        results.append((len(draw), -(p*np.log(p)).sum(), 1-np.square(p).sum()))
    results = np.asarray(results)
    return results.mean(axis=0), results.std(axis=0, ddof=1)


def holm_adjust(p_values):
    p_values = np.asarray(p_values, float)
    order = np.argsort(p_values)
    adjusted = np.empty(len(p_values))
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, (len(p_values)-rank)*p_values[index])
        adjusted[index] = min(1.0, running)
    return adjusted


def significance(p):
    return "****" if p < .0001 else "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "ns"


def plot_comparison(frame, tests, slug, first, second, depth, output_slug=None):
    fig, axes = plt.subplots(1, 3, figsize=(17, 6.5))
    x = np.arange(2)
    for ax, metric in zip(axes, METRICS):
        all_values = []
        for animal in ANIMALS:
            values = []
            for platform, tissue in (first, second):
                row = frame[(frame.animal == animal) & (frame.platform == platform) &
                            (frame.tissue == tissue)].iloc[0]
                values.append(float(row[f"rarefied_{metric}"]))
            all_values.extend(values)
            ax.plot(x, values, marker="o", markersize=9, linestyle="None",
                    color=ANIMAL_COLORS[animal], label=f"Animal {animal}")
        low, high = min(all_values), max(all_values)
        span = max(high-low, abs(high)*1e-6, 1e-9)
        ax.set_ylim(max(0, low-.10*span), high+.18*span)
        ax.set_xticks(x, [DISPLAY[first], DISPLAY[second]], fontweight="bold")
        result = tests[(tests.comparison == slug) & (tests.metric == metric)].iloc[0]
        ax.set_title(f"{metric}\npaired Wilcoxon p={result.p_value:.3f}",
                     fontsize=13, fontweight="bold")
        ax.set_ylabel(metric, fontweight="bold")
        if metric == "Simpson":
            ax.yaxis.set_major_formatter(FormatStrFormatter("%.6f"))
        ax.grid(axis="y", alpha=.2); ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        for label in (*ax.get_xticklabels(), *ax.get_yticklabels()):
            label.set_fontweight("bold")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, title="Animal", loc="center left",
               bbox_to_anchor=(.92, .5), frameon=False,
               prop={"weight": "bold"}, title_fontproperties={"weight": "bold"})
    fig.suptitle(f"{DISPLAY[first]} versus {DISPLAY[second]}: exact CDRH3 diversity\n"
                 f"Replicates pooled; rarefied n={depth:,} sequences per repertoire",
                 fontsize=17, fontweight="bold")
    fig.text(.5, .015, "n=3 paired animals; orange=47, green=48, blue=49",
             ha="center", fontsize=10, fontweight="bold")
    fig.tight_layout(rect=(0, .045, .91, .88))
    fig.savefig(HERE / f"{output_slug or slug}_paired_diversity.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    libraries, stats = read_fasta()
    pooled = defaultdict(Counter)
    for (platform, animal, tissue, replicate), counts in libraries.items():
        pooled[(platform, animal, tissue)].update(counts)
    expected = {(p, a, t) for p in PLATFORMS for a in ANIMALS for t in TISSUES}
    missing = expected-set(pooled)
    if missing:
        raise ValueError(f"Missing pooled repertoires: {sorted(missing)}")
    depth = min(sum(counts.values()) for counts in pooled.values())
    rng = np.random.default_rng(SEED)
    rows = []
    for platform, animal, tissue in sorted(pooled):
        counts = pooled[(platform, animal, tissue)]
        observed = diversity(counts)
        means, sds = rarefy(counts, depth, rng)
        rows.append((platform, animal, tissue, DISPLAY[(platform, tissue)],
                     sum(counts.values()), len(counts), depth, *observed, *means, *sds))
    columns = ["platform", "animal", "tissue", "display_group", "raw_sequences",
               "unique_exact_cdrh3", "rarefaction_depth", "observed_Richness",
               "observed_Shannon", "observed_Simpson", "rarefied_Richness",
               "rarefied_Shannon", "rarefied_Simpson", "rarefied_Richness_sd",
               "rarefied_Shannon_sd", "rarefied_Simpson_sd"]
    frame = pd.DataFrame(rows, columns=columns)
    frame.to_csv(HERE / "sc_wr_pooled_replicates_diversity_by_animal_tissue.csv", index=False)

    test_rows = []
    for slug, first, second in COMPARISONS:
        for metric in METRICS:
            first_values, second_values = [], []
            for animal in ANIMALS:
                a = frame[(frame.platform == first[0]) & (frame.animal == animal) &
                          (frame.tissue == first[1])].iloc[0]
                b = frame[(frame.platform == second[0]) & (frame.animal == animal) &
                          (frame.tissue == second[1])].iloc[0]
                first_values.append(float(a[f"rarefied_{metric}"]))
                second_values.append(float(b[f"rarefied_{metric}"]))
            result = wilcoxon(second_values, first_values, alternative="two-sided", method="exact")
            test_rows.append((slug, DISPLAY[first], DISPLAY[second], metric, len(ANIMALS),
                              result.statistic, result.pvalue,
                              np.mean(first_values), np.mean(second_values)))
    tests = pd.DataFrame(test_rows, columns=["comparison", "first_group", "second_group",
                                             "metric", "n_paired_animals",
                                             "wilcoxon_statistic", "p_value",
                                             "first_group_mean", "second_group_mean"])
    tests["holm_adjusted_p_value"] = holm_adjust(tests.p_value)
    tests["significance"] = tests.holm_adjusted_p_value.map(significance)
    tests.to_csv(HERE / "sc_wr_pooled_replicates_paired_Wilcoxon_tests.csv", index=False)
    for slug, first, second in COMPARISONS:
        plot_comparison(frame, tests, slug, first, second, depth)

    # A second, WR-only analysis retains far more reads for the within-WR tissue
    # comparison. It is intentionally kept separate from the globally rarefied
    # results because values at this depth cannot be compared directly with sc.
    wr_depth = min(sum(counts.values()) for key, counts in pooled.items() if key[0] == "wr")
    wr_rng = np.random.default_rng(SEED + 1)
    wr_rows = []
    for platform, animal, tissue in sorted(k for k in pooled if k[0] == "wr"):
        counts = pooled[(platform, animal, tissue)]
        observed = diversity(counts)
        means, sds = rarefy(counts, wr_depth, wr_rng)
        wr_rows.append((platform, animal, tissue, DISPLAY[(platform, tissue)],
                        sum(counts.values()), len(counts), wr_depth, *observed, *means, *sds))
    wr_frame = pd.DataFrame(wr_rows, columns=columns)
    wr_frame.to_csv(HERE / "wr_only_pooled_replicates_diversity_by_animal_tissue.csv", index=False)

    wr_test_rows = []
    wr_slug = "tissue_within_wr_WRdepth"
    first, second = ("wr", "CPP"), ("wr", "DPP1")
    for metric in METRICS:
        first_values, second_values = [], []
        for animal in ANIMALS:
            a = wr_frame[(wr_frame.animal == animal) & (wr_frame.tissue == "CPP")].iloc[0]
            b = wr_frame[(wr_frame.animal == animal) & (wr_frame.tissue == "DPP1")].iloc[0]
            first_values.append(float(a[f"rarefied_{metric}"]))
            second_values.append(float(b[f"rarefied_{metric}"]))
        result = wilcoxon(second_values, first_values, alternative="two-sided", method="exact")
        wr_test_rows.append((wr_slug, DISPLAY[first], DISPLAY[second], metric, len(ANIMALS),
                             result.statistic, result.pvalue,
                             np.mean(first_values), np.mean(second_values)))
    wr_tests = pd.DataFrame(wr_test_rows, columns=["comparison", "first_group", "second_group",
                                                   "metric", "n_paired_animals",
                                                   "wilcoxon_statistic", "p_value",
                                                   "first_group_mean", "second_group_mean"])
    wr_tests["holm_adjusted_p_value"] = holm_adjust(wr_tests.p_value)
    wr_tests["significance"] = wr_tests.holm_adjusted_p_value.map(significance)
    wr_tests.to_csv(HERE / "wr_only_pooled_replicates_paired_Wilcoxon_tests.csv", index=False)
    plot_comparison(wr_frame, wr_tests, wr_slug, first, second, wr_depth)

    with (HERE / "README.txt").open("w") as handle:
        handle.write(
            f"Input: {FASTA.name}\nIncluded sc sequences: {stats['included_sc']:,}; "
            f"included wr D51 CPP/DPP1 sequences: {stats['included_wr']:,}.\n"
            "Exact complete amino-acid CDRH3 sequences define clonotypes. Technical replicates are "
            "pooled within platform-animal-tissue before analysis. The 12 resulting repertoires "
            f"(2 platforms x 3 animals x 2 tissues) are rarefied to {depth:,} sequences, the global "
            f"minimum, for {REPEATS} subsamples using seed {SEED}.\n"
            "Richness is observed exact CDRH3 count; Shannon uses natural-log entropy; Simpson is "
            "Gini-Simpson (1-sum p_i^2). Observed unrarefied and rarefied mean/SD values are exported.\n"
            "Four two-sided exact paired Wilcoxon comparisons use animal as the matched unit: scCPP "
            "vs wrCPP, scDPP1 vs wrDPP1, scCPP vs scDPP1, and wrCPP vs wrDPP1. Holm adjustment is "
            "applied jointly across all 12 metric-comparison tests. With n=3 animals the smallest "
            "possible two-sided exact Wilcoxon p-value is 0.25; inference is therefore descriptive.\n"
            "sc and wr abundance have different measurement processes (cells versus sequencing reads); "
            "rarefaction equalizes depth but does not remove platform-specific sampling or PCR effects.\n")
        handle.write(
            f"\nA supplementary WR-only CPP-vs-DPP1 analysis is rarefied to {wr_depth:,} reads, "
            "the minimum among the six WR repertoires. This preserves substantially more WR data, "
            "but its diversity values must not be compared directly with sc values rarefied to the "
            f"global depth of {depth:,}. Its three paired Wilcoxon tests are Holm-adjusted as a "
            "separate WR-only family.\n")
    print(f"Created sc/wr diversity analysis: depth={depth:,}; "
          f"WR-only depth={wr_depth:,}; sc={stats['included_sc']:,}; wr={stats['included_wr']:,}")


if __name__ == "__main__":
    main()
