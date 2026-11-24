#!/usr/bin/env python3
"""Pool first-called IGHV alleles to genes and plot top-10 gene usage."""

import csv
import re
import sys
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
FASTA = HERE.parent / "CDR3_Annotated4Clustering_HEAVY_minusgl.fasta"
ANIMALS = ("47", "48", "49")
TISSUES = ("CPP", "CPPdofS", "DPP1", "DPP2", "ILN", "JLN", "PBMC")
DAYS = ("D7", "D30", "D37", "D44", "D51")
D51_TISSUES = ("CPP", "DPP1", "DPP2", "ILN", "JLN", "PBMC")
META_RX = re.compile(
    r"_Animal-[^_]*_(47|48|49)_Timepoint-([^_]+)_Replicate-([ab])_Tissue-([^_]+)_",
    re.I,
)
V_RX = re.compile(r"_(IGHV[^_]+)_(\d+)_", re.I)
COLORS = ("#08306B", "#2171B5", "#4292C6", "#6BAED6", "#9ECAE1",
          "#F28E2B", "#59A14F", "#E15759", "#B279A2", "#76B7B2")
# Muted, contrasting colors used only for grouped bar charts. The stacked-chart
# gene palette above is intentionally unchanged.
BAR_COLORS = ("#4C78A8", "#F28E2B", "#59A14F", "#E15759", "#B279A2",
              "#76B7B2", "#EDC948", "#9C755F", "#BAB0AC", "#A0CBE8")
# Light and medium magenta for pooled tissue comparisons.
MAGENTA_COLORS = ("#E6A3D0", "#C653A0")
D51_MAGENTA_COLORS = ("#F2C9E5", "#EAB1D9", "#E199CD",
                      "#D981C1", "#D069B5", "#C653A0")
MAGENTA_PLOTS = {
    f"pooled_IGHV_top10_{slug}.png" for slug in (
        "CPP_vs_CPPdofS", "CPP_vs_DPP1", "CPP_vs_DPP2",
        "CPP_vs_DPP_pooled", "ILN_vs_JLN", "DPP1_vs_DPP2",
    )
}
# Match the shared cdrh3_color_style.py animal palette by identity.
PBMC_ANIMAL_COLORS = {'Animal 47': '#1F77B4', 'Animal 48': '#F28E2B', 'Animal 49': '#59A14F'}
BAR_ONLY = "--bar-only" in sys.argv
PIE_ONLY = "--pie-only" in sys.argv


def natural(value):
    return tuple(int(x) if x.isdigit() else x for x in re.split(r"(\d+)", value))


def pooled_gene(raw_call):
    """Keep the first call and remove its terminal allele suffix."""
    first = raw_call.split(",", 1)[0]
    return re.sub(r"\*\d+$", "", first)


def scan():
    counts = Counter()
    mappings = Counter()
    parsed = bad = 0
    with FASTA.open() as handle:
        for line in handle:
            if not line.startswith(">"):
                continue
            meta = META_RX.search(line)
            vmatch = V_RX.search(line)
            if not meta or not vmatch:
                bad += 1
                continue
            animal, day, replicate, tissue = meta.groups()
            raw = vmatch.group(1)
            first = raw.split(",", 1)[0]
            gene = pooled_gene(raw)
            # Replicate is parsed only to validate the header, then deliberately
            # omitted from the key so a and b are pooled at ingestion.
            counts[(animal, tissue, day.upper(), gene)] += 1
            mappings[(raw, first, gene)] += 1
            parsed += 1
    if bad:
        raise RuntimeError(f"Could not parse metadata/IGHV from {bad:,} headers")
    return counts, mappings, parsed


def aggregate(counts, selector):
    """Return {display_group: Counter(gene -> reads)}."""
    result = {}
    for key, n in counts.items():
        group = selector(key)
        if group is None:
            continue
        result.setdefault(group, Counter())[key[3]] += n
    return result


def frequencies(group_counts, genes):
    total = sum(group_counts.values())
    values = np.array([100 * group_counts[g] / total if total else 0 for g in genes])
    return values, total


def grouped_plot(groups, top10, title, filename, subtitle):
    if "CPP_vs_CPPdofS" in filename:
        groups = {"CPP D30": groups["CPPdofS"], "CPP D51": groups["CPP"]}
        title = "CPP D30 versus CPP D51: pooled IGHV gene usage"
        subtitle = "Animals and replicates pooled"
    if PIE_ONLY:
        return
    palette = MAGENTA_COLORS if filename in MAGENTA_PLOTS else BAR_COLORS
    if filename == "pooled_IGHV_top10_D51_tissues.png":
        palette = D51_MAGENTA_COLORS
    labels = list(groups)
    x = np.arange(len(top10))
    width = min(0.8 / max(len(labels), 1), 0.32)
    fig, ax = plt.subplots(figsize=(15, 7.5))
    start = -(len(labels) - 1) * width / 2
    for i, label in enumerate(labels):
        vals, total = frequencies(groups[label], top10)
        ax.bar(x + start + i * width, vals, width, label=label,
               color=(PBMC_ANIMAL_COLORS[label]
                      if filename == "pooled_IGHV_top10_PBMC_animals.png"
                      else palette[i % len(palette)]))
    ax.set_xticks(x, top10, rotation=45, ha="right", fontweight="bold")
    ylabel = "Frequency (%)" if filename == "pooled_IGHV_top10_PBMC_animals.png" else "Frequency within group (%)"
    ax.set_ylabel(ylabel, fontweight="bold")
    ax.grid(axis="y", alpha=0.22)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8, ncol=min(3, len(labels)))
    fig.suptitle(title, fontsize=15, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, subtitle, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    fig.savefig(HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def stacked_plot(groups, top10, title, filename, subtitle):
    if "CPP_vs_CPPdofS" in filename:
        groups = {"CPP D30": groups["CPPdofS"], "CPP D51": groups["CPP"]}
        title = "CPP D30 versus CPP D51: pooled IGHV gene usage"
        subtitle = "Animals and replicates pooled"
    """Draw a 100%-stacked composition chart: global top 10 plus Other."""
    if BAR_ONLY or PIE_ONLY:
        return
    labels = list(groups)
    categories = list(top10) + ["Other"]
    palette = list(COLORS) + ["#BDBDBD"]
    fig, ax = plt.subplots(figsize=(13, max(5.5, 0.75 * len(labels) + 2.5)))
    y = np.arange(len(labels))
    left = np.zeros(len(labels))
    matrix = []
    for label in labels:
        c = groups[label]
        total = sum(c.values())
        row = [100 * c[g] / total if total else 0 for g in top10]
        row.append(max(0.0, 100.0 - sum(row)))
        matrix.append(row)
    matrix = np.asarray(matrix)
    for j, category in enumerate(categories):
        bars = ax.barh(y, matrix[:, j], left=left, color=palette[j],
                       label=category, edgecolor="white", linewidth=0.35)
        for i, bar in enumerate(bars):
            value = matrix[i, j]
            if value >= 4:
                ax.text(left[i] + value / 2, bar.get_y() + bar.get_height() / 2,
                        f"{value:.1f}%", ha="center", va="center", fontsize=7,
                        fontweight="bold", color="white" if j < 5 else "black")
        left += matrix[:, j]
    ax.set_yticks(y, labels, fontweight="bold")
    ax.invert_yaxis()
    ax.set_xlim(0, 100)
    ax.set_xlabel("IGHV composition within group (%)", fontweight="bold")
    ax.grid(axis="x", alpha=0.18)
    ax.set_axisbelow(True)
    larger_legend = filename == "pooled_IGHV_top10_PBMC_animals_stacked.png"
    ax.legend(title="Pooled IGHV gene", bbox_to_anchor=(1.01, 1), loc="upper left",
              frameon=False, fontsize=12 if larger_legend else 8,
              title_fontsize=13 if larger_legend else None)
    fig.suptitle(title, fontsize=15, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, subtitle, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 0.84, 0.90))
    fig.savefig(HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def facet_plot(facets, top10, title, filename):
    if PIE_ONLY:
        return
    fig, axes = plt.subplots(1, 3, figsize=(22, 7), sharey=True)
    x = np.arange(len(top10))
    width = 0.84 / len(DAYS)
    for ax, animal in zip(axes, ANIMALS):
        groups = facets[animal]
        for i, day in enumerate(DAYS):
            vals, total = frequencies(groups[day], top10)
            ax.bar(x - 0.42 + width / 2 + i * width, vals, width,
                   label=day, color=BAR_COLORS[i])
        ax.set_xticks(x, top10, rotation=65, ha="right", fontsize=8, fontweight="bold")
        ax.set_title(f"Animal {animal}", fontweight="bold")
        ax.grid(axis="y", alpha=0.2)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Frequency within PBMC animal-day (%)", fontweight="bold")
    axes[-1].legend(frameon=False, fontsize=8)
    fig.suptitle(title, fontsize=16, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def facet_stacked_plot(facets, top10, title, filename):
    if BAR_ONLY or PIE_ONLY:
        return
    tidy = filename == "pooled_IGHV_top10_PBMC_days_by_animal_stacked.png"
    categories = list(top10) + ["Other"]
    palette = list(COLORS) + ["#BDBDBD"]
    fig, axes = plt.subplots(1, 3, figsize=(24, 8) if tidy else (21, 7), sharex=True)
    y = np.arange(len(DAYS))
    for ax, animal in zip(axes, ANIMALS):
        groups = facets[animal]
        left = np.zeros(len(DAYS))
        matrix = []
        for day in DAYS:
            c = groups[day]
            total = sum(c.values())
            row = [100 * c[g] / total if total else 0 for g in top10]
            row.append(max(0.0, 100.0 - sum(row)))
            matrix.append(row)
        matrix = np.asarray(matrix)
        for j, category in enumerate(categories):
            ax.barh(y, matrix[:, j], left=left, color=palette[j], label=category,
                    edgecolor="white", linewidth=0.3)
            left += matrix[:, j]
        ax.set_yticks(y, DAYS, fontweight="bold", fontsize=17 if tidy else 10)
        ax.invert_yaxis()
        ax.set_xlim(0, 100)
        ax.set_title(f"A{animal}" if tidy else f"Animal {animal}",
                     fontweight="bold", fontsize=23 if tidy else 12, pad=14)
        ax.set_xlabel("Frequency (%)", fontweight="bold", fontsize=18 if tidy else 10, labelpad=10)
        if tidy:
            for tick in ax.get_xticklabels():
                tick.set_fontsize(16)
                tick.set_fontweight("bold")
            ax.spines[["top", "right"]].set_visible(False)
        ax.grid(axis="x", alpha=0.18)
        ax.set_axisbelow(True)
    larger_legend = filename == "pooled_IGHV_top10_PBMC_days_by_animal_stacked.png"
    legend = axes[-1].legend(title="Pooled IGHV gene", bbox_to_anchor=(1.01, 1),
                    loc="upper left", frameon=False,
                    prop={"size": 18, "weight": "bold"} if tidy else {"size": 8},
                    handlelength=2, handleheight=1.2, labelspacing=.65,
                    title_fontsize=19 if tidy else None)
    if tidy:
        legend.get_title().set_fontweight("bold")
    fig.suptitle(title, fontsize=26 if tidy else 16, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=3 if tidy else 1.08)
    fig.savefig(HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def overall_pie(global_counts, top10):
    values = [global_counts[g] for g in top10]
    other = sum(global_counts.values()) - sum(values)
    values.append(other)
    labels = list(top10) + ["Other"]
    palette = list(COLORS) + ["#BDBDBD"]

    fig, ax = plt.subplots(figsize=(11, 8.5))
    wedges, _ = ax.pie(
        values, colors=palette, startangle=90, counterclock=False,
        wedgeprops={"edgecolor": "white", "linewidth": 1.0},
    )
    total = sum(values)
    for wedge, value in zip(wedges, values):
        pct = 100 * value / total
        if pct < 2:
            continue
        angle = np.deg2rad((wedge.theta1 + wedge.theta2) / 2)
        x, y = np.cos(angle), np.sin(angle)
        ax.annotate(
            f"{pct:.1f}%", xy=(0.98 * x, 0.98 * y),
            xytext=(1.08 * x, 1.08 * y),
            ha="left" if x >= 0 else "right", va="center",
            fontsize=10, fontweight="bold",
            arrowprops={"arrowstyle": "-", "color": "#555555", "lw": 0.9,
                        "shrinkA": 0, "shrinkB": 0},
        )
    ax.legend(wedges, labels, title="Pooled IGHV gene", loc="center left",
              bbox_to_anchor=(1.0, 0.5), frameon=False)
    ax.set_title("Overall pooled IGHV gene distribution", fontsize=16,
                 fontweight="bold", pad=18)
    ax.axis("equal")
    fig.tight_layout()
    fig.savefig(HERE / "pooled_IGHV_top10_overall_pie.png", dpi=300,
                bbox_inches="tight")
    plt.close(fig)


def write_long_table(filename, scope, groups, genes):
    with (HERE / filename).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["scope", "group", "pooled_ighv_gene", "raw_count",
                         "group_total", "percent_frequency"])
        for group, c in groups.items():
            total = sum(c.values())
            for gene in genes:
                n = c[gene]
                writer.writerow([scope, group, gene, n, total,
                                 f"{100*n/total if total else 0:.10f}"])


def main():
    counts, mappings, parsed = scan()
    global_counts = Counter()
    for key, n in counts.items():
        global_counts[key[3]] += n
    all_genes = sorted(global_counts, key=natural)
    top10 = [g for g, _ in global_counts.most_common(10)]

    with (HERE / "IGHV_allele_to_pooled_gene_mapping.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["observed_raw_ighv_calls", "first_ighv_call_used",
                    "pooled_ighv_gene", "raw_count"])
        for key, n in mappings.most_common():
            w.writerow([*key, n])

    with (HERE / "pooled_ighv_counts_by_animal_tissue_timepoint.csv").open("w", newline="") as h:
        w = csv.writer(h)
        w.writerow(["animal", "tissue", "timepoint",
                    "pooled_ighv_gene", "raw_count"])
        for key, n in sorted(counts.items()):
            w.writerow([*key, n])

    overall = {"Overall": global_counts}
    animals = aggregate(counts, lambda k: f"Animal {k[0]}")
    overall_animals = {**overall, **animals}
    tissues = aggregate(counts, lambda k: k[1])
    pbmc_days = aggregate(counts, lambda k: k[2] if k[1] == "PBMC" else None)
    pbmc_days = {day: pbmc_days[day] for day in DAYS}
    pbmc_animals = aggregate(counts, lambda k: f"Animal {k[0]}" if k[1] == "PBMC" else None)
    d51 = aggregate(counts, lambda k: k[1] if k[2] == "D51" and k[1] in D51_TISSUES else None)
    d51 = {tissue: d51[tissue] for tissue in D51_TISSUES}
    dpp_pooled = aggregate(counts, lambda k: "DPP pooled" if k[1] in ("DPP1", "DPP2") else None)
    cpp_dpp = {"CPP": tissues["CPP"], "DPP pooled": dpp_pooled["DPP pooled"]}

    pbmc_facets = {
        animal: aggregate(
            counts,
            lambda k, a=animal: k[2] if k[0] == a and k[1] == "PBMC" else None,
        ) for animal in ANIMALS
    }

    # Complete frequency tables retain every pooled gene, not only the top 10.
    scopes = {
        "overall": overall,
        "animals": animals,
        "tissues_all_available_days": tissues,
        "PBMC_days": pbmc_days,
        "PBMC_animals_all_days": pbmc_animals,
        "D51_tissues": d51,
        "DPP1_vs_DPP2": {x: tissues[x] for x in ("DPP1", "DPP2")},
        "CPP_vs_DPP_pooled": cpp_dpp,
    }
    for name, groups in scopes.items():
        write_long_table(f"pooled_ighv_frequency_{name}.csv", name, groups, all_genes)

    grouped_plot(overall, top10, "Overall pooled IGHV gene distribution",
                 "pooled_IGHV_top10_overall.png",
                 "Alleles pooled to genes; first IGHV call; all sequences")
    grouped_plot(overall_animals, top10, "Overall versus animal IGHV usage",
                 "pooled_IGHV_top10_overall_vs_animals.png",
                 "Overall and each animal independently normalized")
    grouped_plot(animals, top10, "Pooled IGHV gene usage by animal",
                 "pooled_IGHV_top10_animals.png",
                 "All tissues, days and replicates pooled within animal")
    grouped_plot(pbmc_days, top10, "PBMC pooled IGHV gene usage by day",
                 "pooled_IGHV_top10_PBMC_days.png",
                 "All animals and replicates pooled within PBMC day")
    grouped_plot(pbmc_animals, top10, "PBMC pooled IGHV gene usage by animal",
                 "pooled_IGHV_top10_PBMC_animals.png",
                 "All PBMC days and replicates pooled within animal")
    facet_plot(pbmc_facets, top10, "PBMC pooled IGHV usage by day within animal",
               "pooled_IGHV_top10_PBMC_days_by_animal.png")
    grouped_plot({x: tissues[x] for x in ("CPP", "DPP1")}, top10,
                 "CPP versus DPP1 pooled IGHV gene usage",
                 "pooled_IGHV_top10_CPP_vs_DPP1.png", "Animals and replicates pooled")
    grouped_plot({x: tissues[x] for x in ("CPP", "DPP2")}, top10,
                 "CPP versus DPP2 pooled IGHV gene usage",
                 "pooled_IGHV_top10_CPP_vs_DPP2.png", "Animals and replicates pooled")
    grouped_plot({x: tissues[x] for x in ("DPP1", "DPP2")}, top10,
                 "DPP1 versus DPP2 pooled IGHV gene usage",
                 "pooled_IGHV_top10_DPP1_vs_DPP2.png", "Animals and replicates pooled")
    grouped_plot(cpp_dpp, top10, "CPP versus pooled DPP1+DPP2 IGHV gene usage",
                 "pooled_IGHV_top10_CPP_vs_DPP_pooled.png", "Animals and replicates pooled")
    grouped_plot({x: tissues[x] for x in ("CPP", "CPPdofS")}, top10,
                 "CPP versus CPPdofS pooled IGHV gene usage",
                 "pooled_IGHV_top10_CPP_vs_CPPdofS.png",
                 "CPP D51 versus CPPdofS D30; animals and replicates pooled")
    grouped_plot({x: tissues[x] for x in ("ILN", "JLN")}, top10,
                 "ILN versus JLN pooled IGHV gene usage",
                 "pooled_IGHV_top10_ILN_vs_JLN.png", "D51; animals and replicates pooled")
    grouped_plot(d51, top10, "Pooled IGHV gene usage across D51 tissues",
                 "pooled_IGHV_top10_D51_tissues.png",
                 "Animals and replicates pooled within tissue")
    overall_pie(global_counts, top10)

    # Matching 100%-stacked frequency charts (top 10 genes plus Other).
    stacked_plot(overall, top10, "Overall pooled IGHV gene composition",
                 "pooled_IGHV_top10_overall_stacked.png",
                 "Global top 10 pooled genes plus Other")
    stacked_plot(overall_animals, top10, "Overall versus animal IGHV composition",
                 "pooled_IGHV_top10_overall_vs_animals_stacked.png",
                 "Each bar independently normalized to 100%")
    stacked_plot(animals, top10, "Pooled IGHV gene composition by animal",
                 "pooled_IGHV_top10_animals_stacked.png",
                 "All tissues, days and replicates pooled within animal")
    stacked_plot(pbmc_days, top10, "PBMC pooled IGHV composition by day",
                 "pooled_IGHV_top10_PBMC_days_stacked.png",
                 "All animals and replicates pooled within PBMC day")
    stacked_plot(pbmc_animals, top10, "PBMC pooled IGHV composition by animal",
                 "pooled_IGHV_top10_PBMC_animals_stacked.png",
                 "All PBMC days and replicates pooled within animal")
    facet_stacked_plot(pbmc_facets, top10,
                       "PBMC pooled IGHV composition by day within animal",
                       "pooled_IGHV_top10_PBMC_days_by_animal_stacked.png")
    stacked_plot({x: tissues[x] for x in ("CPP", "DPP1")}, top10,
                 "CPP versus DPP1 pooled IGHV composition",
                 "pooled_IGHV_top10_CPP_vs_DPP1_stacked.png",
                 "Animals and replicates pooled")
    stacked_plot({x: tissues[x] for x in ("CPP", "DPP2")}, top10,
                 "CPP versus DPP2 pooled IGHV composition",
                 "pooled_IGHV_top10_CPP_vs_DPP2_stacked.png",
                 "Animals and replicates pooled")
    stacked_plot({x: tissues[x] for x in ("DPP1", "DPP2")}, top10,
                 "DPP1 versus DPP2 pooled IGHV composition",
                 "pooled_IGHV_top10_DPP1_vs_DPP2_stacked.png",
                 "Animals and replicates pooled")
    stacked_plot(cpp_dpp, top10, "CPP versus pooled DPP1+DPP2 IGHV composition",
                 "pooled_IGHV_top10_CPP_vs_DPP_pooled_stacked.png",
                 "Animals and replicates pooled")
    stacked_plot({x: tissues[x] for x in ("CPP", "CPPdofS")}, top10,
                 "CPP versus CPPdofS pooled IGHV composition",
                 "pooled_IGHV_top10_CPP_vs_CPPdofS_stacked.png",
                 "CPP D51 versus CPPdofS D30; animals and replicates pooled")
    stacked_plot({x: tissues[x] for x in ("ILN", "JLN")}, top10,
                 "ILN versus JLN pooled IGHV composition",
                 "pooled_IGHV_top10_ILN_vs_JLN_stacked.png",
                 "D51; animals and replicates pooled")
    stacked_plot(d51, top10, "Pooled IGHV composition across D51 tissues",
                 "pooled_IGHV_top10_D51_tissues_stacked.png",
                 "Animals and replicates pooled within tissue")

    with (HERE / "top10_pooled_IGHV_genes.txt").open("w") as h:
        h.write("Rank\tPooled_IGHV_gene\tRaw_count\tOverall_percent\n")
        for rank, gene in enumerate(top10, 1):
            n = global_counts[gene]
            h.write(f"{rank}\t{gene}\t{n}\t{100*n/parsed:.10f}\n")

    with (HERE / "README.txt").open("w") as h:
        h.write(
            f"Input: {FASTA.name}\nHeaders analyzed: {parsed:,}\n"
            f"Distinct pooled IGHV genes: {len(all_genes)}\n"
            "Method: retain the first comma-separated IGHV call, then remove the "
            "terminal allele suffix (for example IGHV1-10*01 and IGHV1-10*02 both "
            "become IGHV1-10).\nTop 10 genes were selected by raw abundance across "
            "the complete FASTA and held constant in every plot. Each displayed "
            "group is normalized independently using all IGHV-assigned sequences "
            "in that group as denominator: percent = 100 * gene_count/group_total. "
            "Consequently, the ten plotted bars need not sum to 100%; complete "
            "all-gene frequencies are provided in CSV files. Grouped bar charts "
            "show top-10 within-group frequencies; matching 100%-stacked charts "
            "show the same top 10 plus Other. Replicate is not an analysis factor: "
            "replicates a and b are pooled at ingestion in every output.\n"
            "PBMC day plots use D7,D30,D37,D44,D51. D51 tissue plots contain "
            "CPP,DPP1,DPP2,ILN,JLN,PBMC. The general tissue scope uses all available "
            "days (PBMC all days, CPPdofS D30, other tissues D51).\n"
        )

    print(f"Analyzed {parsed:,} headers; {len(all_genes)} pooled genes")
    print("Top 10:", ", ".join(top10))


if __name__ == "__main__":
    main()
