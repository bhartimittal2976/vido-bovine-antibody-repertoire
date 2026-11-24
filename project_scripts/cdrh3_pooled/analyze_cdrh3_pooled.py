#!/usr/bin/env python3
"""Pooled CDRH3 length distributions and isotype-stacked length profiles."""

import sys as _style_sys
from pathlib import Path as _StylePath
_style_root = next(p for p in _StylePath(__file__).resolve().parents if (p / "cdrh3_color_style.py").exists())
_style_sys.path.insert(0, str(_style_root))
from cdrh3_color_style import save_figure
import csv
import math
import re
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
ISO_OUT = ROOT / "cdrh3_isotype_pooled"
FASTA = ROOT / "CDR3_Annotated4Clustering_HEAVY_minusgl.fasta"
ANIMALS = ("47", "48", "49")
DAYS = ("D7", "D30", "D37", "D44", "D51")
D51_TISSUES = ("CPP", "DPP1", "DPP2", "ILN", "JLN", "PBMC")
ISOTYPES = ("IgA", "IgG", "IgM")
GROUP_COLORS = ("#4C78A8", "#F28E2B", "#59A14F", "#E15759", "#B279A2",
                "#76B7B2", "#EDC948", "#9C755F", "#BAB0AC")
from cdrh3_color_style import ISO_COLORS as ISO_COLORS
RX = re.compile(
    r"_Animal-[^_]*_(47|48|49)_Timepoint-([^_]+)_Replicate-([ab])_"
    r"Tissue-([^_]+)_Isotype-(.*?)_IGHV", re.I
)
MAP = {
    "NoISO-IgH": "NoIso", "PrimerIsotype-IgA": "IgA",
    "PrimerIsotype-IgA,PrimerIsotype-IgL": "NoIso",
    "PrimerIsotype-IgD-M2": "IgM",
    "PrimerIsotype-IgD-M2,PrimerIsotype-IgA": "NoIso",
    "PrimerIsotype-IgG": "IgG",
    "PrimerIsotype-IgG,PrimerIsotype-IgA": "NoIso",
    "PrimerIsotype-IgG,PrimerIsotype-IgD-M2": "NoIso",
    "PrimerIsotype-IgG,PrimerIsotype-IgL": "NoIso",
    "PrimerIsotype-IgG,PrimerIsotype-IgM1,PrimerIsotype-IgD-M2": "NoIso",
    "PrimerIsotype-IgK": "NoIso", "PrimerIsotype-IgL": "NoIso",
    "PrimerIsotype-IgM1": "IgM",
    "PrimerIsotype-IgM1,PrimerIsotype-IgD-M2": "IgM",
    "PrimerIsotype-IgM1,PrimerIsotype-IgD-M2,PrimerIsotype-IgA": "NoIso",
    "PrimerIsotype-IgM1,PrimerIsotype-IgD-M2,PrimerIsotype-IgL": "NoIso",
}


def canonical(label):
    return re.sub(r"_PrimerIsotype-", ",PrimerIsotype-", label.strip())


def scan():
    lengths = Counter()
    iso_lengths = Counter()
    parsed = noiso = 0
    metadata = None
    sequence = []

    def finish():
        nonlocal parsed, noiso
        if metadata is None:
            return
        animal, tissue, day, iso = metadata
        length = len("".join(sequence).strip())
        if length <= 0:
            raise RuntimeError("Empty sequence encountered")
        lengths[(animal, tissue, day, length)] += 1
        parsed += 1
        if iso == "NoIso":
            noiso += 1
        else:
            iso_lengths[(animal, tissue, day, iso, length)] += 1

    with FASTA.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">"):
                finish()
                match = RX.search(line)
                if not match:
                    raise RuntimeError(f"Unparsed header near record {parsed + 1:,}")
                animal, day, _rep, tissue, label = match.groups()
                label = canonical(label)
                if label not in MAP:
                    raise RuntimeError(f"Unknown isotype label: {label}")
                metadata = (animal, tissue, day.upper(), MAP[label])
                sequence = []
            elif line:
                sequence.append(line)
        finish()
    return lengths, iso_lengths, parsed, noiso


def aggregate_length(counts, selector):
    out = {}
    for key, n in counts.items():
        group = selector(key)
        if group is not None:
            out.setdefault(group, Counter())[key[3]] += n
    return out


def aggregate_iso(counts, selector):
    out = {}
    for key, n in counts.items():
        group = selector(key)
        if group is not None:
            out.setdefault(group, Counter())[(key[3], key[4])] += n
    return out


def percent_vector(counter, observed_lengths):
    total = sum(counter.values())
    return np.array([100 * counter[length] / total if total else 0
                     for length in observed_lengths]), total


def bar_plot(groups, observed_lengths, title, filename, subtitle="Replicates pooled"):
    if "CPP_vs_CPPdofS" in filename:
        groups = {"CPP D30": groups["CPPdofS"], "CPP D51": groups["CPP"]}
        title = "CPP D30 versus CPP D51: CDRH3 length distribution"
    groups = dict(sorted(groups.items(), key=lambda pair: (0, int(pair[0].split()[1])) if pair[0].startswith("Animal ") else (-1, list(groups).index(pair[0]))))
    labels = list(groups)
    x = np.arange(len(observed_lengths))
    width = min(0.82 / len(labels), 0.34)
    start = -(len(labels) - 1) * width / 2
    fig, ax = plt.subplots(figsize=(17, 7.5))
    for i, label in enumerate(labels):
        values, _ = percent_vector(groups[label], observed_lengths)
        ax.bar(x + start + i * width, values, width, label=label,
               color=GROUP_COLORS[i % len(GROUP_COLORS)])
    tick_idx = np.arange(0, len(observed_lengths), 5)
    ax.set_xticks(tick_idx, [observed_lengths[i] for i in tick_idx], fontweight="bold")
    ax.set_xlabel("CDRH3 length (amino acids)", fontweight="bold")
    ax.set_ylabel("Frequency within group (%)", fontweight="bold")
    ax.grid(axis="y", alpha=0.2)
    ax.set_axisbelow(True)
    ax.legend(title="Group", frameon=False, ncol=min(3, len(labels)))
    fig.suptitle(title, fontsize=16, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, subtitle, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    save_figure(fig, HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def line_plot(groups, observed_lengths, title, filename, subtitle="Replicates pooled"):
    if "CPP_vs_CPPdofS" in filename:
        groups = {"CPP D30": groups["CPPdofS"], "CPP D51": groups["CPP"]}
        title = "CPP D30 versus CPP D51: CDRH3 length distribution"
    fig, ax = plt.subplots(figsize=(15, 7.5))
    groups = dict(sorted(groups.items(), key=lambda pair: (0, int(pair[0].split()[1])) if pair[0].startswith("Animal ") else (-1, list(groups).index(pair[0]))))
    for i, (label, counter) in enumerate(groups.items()):
        values, _ = percent_vector(counter, observed_lengths)
        ax.plot(observed_lengths, values, marker="o", markersize=3, linewidth=2,
                label=label, color=GROUP_COLORS[i % len(GROUP_COLORS)])
    ax.set_xlabel("CDRH3 length (amino acids)", fontweight="bold")
    ax.set_ylabel("Frequency within group (%)", fontweight="bold")
    ax.grid(alpha=0.2)
    ax.set_axisbelow(True)
    ax.legend(title="Group", frameon=False, ncol=min(3, len(groups)))
    fig.suptitle(title, fontsize=16, fontweight="bold", y=0.98)
    fig.text(0.5, 0.935, subtitle, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.90))
    save_figure(fig, HERE / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def stacked_isotype_plot(groups, observed_lengths, title, filename,
                          subtitle="Replicates pooled; NoIso excluded"):
    if "CPP_vs_CPPdofS" in filename:
        groups = {"CPP D30": groups["CPPdofS"], "CPP D51": groups["CPP"]}
        title = "CPP D30 versus CPP D51: CDRH3 length distribution by isotype"
    groups = dict(sorted(groups.items(), key=lambda pair: (0, int(pair[0].split()[1])) if pair[0].startswith("Animal ") else (-1, list(groups).index(pair[0]))))
    labels = list(groups)
    n = len(labels)
    cols = min(3, n)
    rows = math.ceil(n / cols)
    fig, axes = plt.subplots(rows, cols, figsize=(7 * cols, 5 * rows),
                             squeeze=False, sharex=True, sharey=True)
    for ax, label in zip(axes.ravel(), labels):
        counter = groups[label]
        total = sum(counter.values())
        bottom = np.zeros(len(observed_lengths))
        for iso in ISOTYPES:
            values = np.array([100 * counter[(iso, length)] / total if total else 0
                               for length in observed_lengths])
            ax.bar(observed_lengths, values, bottom=bottom, width=0.9,
                   color=ISO_COLORS[iso], label=iso)
            bottom += values
        if n > 1:
            ax.set_title(label, fontweight="bold")
        ax.grid(axis="y", alpha=0.18)
        ax.set_axisbelow(True)
        ax.set_xlabel("CDRH3 length (aa)", fontweight="bold")
        ax.set_ylabel("Frequency of group (%)", fontweight="bold")
    for ax in axes.ravel()[n:]:
        ax.remove()
    handles = [plt.Rectangle((0, 0), 1, 1, color=ISO_COLORS[i]) for i in ISOTYPES]
    fig.legend(handles, ISOTYPES, title="Isotype", loc="center left",
               bbox_to_anchor=(0.925, 0.5), frameon=False)
    fig.suptitle(title, fontsize=16, fontweight="bold", y=0.98)
    fig.text(0.5, 0.90, subtitle, ha="center", fontsize=9)
    fig.tight_layout(rect=(0, 0, 0.92, 0.84))
    save_figure(fig, ISO_OUT / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def build_scopes(lengths, iso_lengths):
    overall_l = {"Overall": Counter()}
    for key, n in lengths.items(): overall_l["Overall"][key[3]] += n
    overall_i = {"Overall": Counter()}
    for key, n in iso_lengths.items(): overall_i["Overall"][(key[3], key[4])] += n

    animals_l = aggregate_length(lengths, lambda k: f"Animal {k[0]}")
    animals_i = aggregate_iso(iso_lengths, lambda k: f"Animal {k[0]}")
    tissues_l = aggregate_length(lengths, lambda k: k[1])
    tissues_i = aggregate_iso(iso_lengths, lambda k: k[1])
    days_l_raw = aggregate_length(lengths, lambda k: k[2] if k[1] == "PBMC" else None)
    days_i_raw = aggregate_iso(iso_lengths, lambda k: k[2] if k[1] == "PBMC" else None)
    days_l = {d: days_l_raw[d] for d in DAYS}; days_i = {d: days_i_raw[d] for d in DAYS}
    pbmc_a_l = aggregate_length(lengths, lambda k: f"Animal {k[0]}" if k[1] == "PBMC" else None)
    pbmc_a_i = aggregate_iso(iso_lengths, lambda k: f"Animal {k[0]}" if k[1] == "PBMC" else None)
    d51_l_raw = aggregate_length(lengths, lambda k: k[1] if k[2] == "D51" and k[1] in D51_TISSUES else None)
    d51_i_raw = aggregate_iso(iso_lengths, lambda k: k[1] if k[2] == "D51" and k[1] in D51_TISSUES else None)
    d51_l = {t: d51_l_raw[t] for t in D51_TISSUES}; d51_i = {t: d51_i_raw[t] for t in D51_TISSUES}
    dpp_l = aggregate_length(lengths, lambda k: "DPP pooled" if k[1] in ("DPP1", "DPP2") else None)
    dpp_i = aggregate_iso(iso_lengths, lambda k: "DPP pooled" if k[1] in ("DPP1", "DPP2") else None)

    length_scopes = {
        "overall": overall_l, "animals": animals_l,
        "overall_vs_animals": {**overall_l, **animals_l},
        "PBMC_days": days_l, "PBMC_animals": pbmc_a_l,
        "CPP_vs_DPP1": {x: tissues_l[x] for x in ("CPP", "DPP1")},
        "CPP_vs_DPP2": {x: tissues_l[x] for x in ("CPP", "DPP2")},
        "DPP1_vs_DPP2": {x: tissues_l[x] for x in ("DPP1", "DPP2")},
        "CPP_vs_DPP_pooled": {"CPP": tissues_l["CPP"], "DPP pooled": dpp_l["DPP pooled"]},
        "CPP_vs_CPPdofS": {x: tissues_l[x] for x in ("CPP", "CPPdofS")},
        "ILN_vs_JLN": {x: tissues_l[x] for x in ("ILN", "JLN")},
        "D51_tissues": d51_l,
    }
    iso_scopes = {
        "overall": overall_i, "animals": animals_i,
        "overall_vs_animals": {**overall_i, **animals_i},
        "PBMC_days": days_i, "PBMC_animals": pbmc_a_i,
        "CPP_vs_DPP1": {x: tissues_i[x] for x in ("CPP", "DPP1")},
        "CPP_vs_DPP2": {x: tissues_i[x] for x in ("CPP", "DPP2")},
        "DPP1_vs_DPP2": {x: tissues_i[x] for x in ("DPP1", "DPP2")},
        "CPP_vs_DPP_pooled": {"CPP": tissues_i["CPP"], "DPP pooled": dpp_i["DPP pooled"]},
        "CPP_vs_CPPdofS": {x: tissues_i[x] for x in ("CPP", "CPPdofS")},
        "ILN_vs_JLN": {x: tissues_i[x] for x in ("ILN", "JLN")},
        "D51_tissues": d51_i,
    }
    for animal in ANIMALS:
        lraw = aggregate_length(lengths, lambda k, a=animal: k[2] if k[0] == a and k[1] == "PBMC" else None)
        iraw = aggregate_iso(iso_lengths, lambda k, a=animal: k[2] if k[0] == a and k[1] == "PBMC" else None)
        length_scopes[f"PBMC_days_animal{animal}"] = {d: lraw[d] for d in DAYS}
        iso_scopes[f"PBMC_days_animal{animal}"] = {d: iraw[d] for d in DAYS}
    return length_scopes, iso_scopes


def title_for(scope):
    return "CDRH3 length distribution: " + scope.replace("_", " ")


def write_tables(length_scopes, iso_scopes, observed_lengths):
    with (HERE / "cdrh3_length_frequency_all_comparisons.csv").open("w", newline="") as h:
        w = csv.writer(h); w.writerow(["scope", "group", "cdrh3_length_aa", "raw_count", "group_total", "percent_frequency"])
        for scope, groups in length_scopes.items():
            for group, c in groups.items():
                total = sum(c.values())
                for length in observed_lengths:
                    w.writerow([scope, group, length, c[length], total,
                                f"{100*c[length]/total if total else 0:.10f}"])
    with (ISO_OUT / "cdrh3_isotype_length_frequency_all_comparisons.csv").open("w", newline="") as h:
        w = csv.writer(h); w.writerow(["scope", "group", "isotype", "cdrh3_length_aa", "raw_count", "group_total_three_isotypes", "percent_frequency_of_group"])
        for scope, groups in iso_scopes.items():
            for group, c in groups.items():
                total = sum(c.values())
                for iso in ISOTYPES:
                    for length in observed_lengths:
                        n = c[(iso, length)]
                        w.writerow([scope, group, iso, length, n, total,
                                    f"{100*n/total if total else 0:.10f}"])


def main():
    ISO_OUT.mkdir(exist_ok=True)
    lengths, iso_lengths, parsed, noiso = scan()
    observed_lengths = list(range(min(k[3] for k in lengths), max(k[3] for k in lengths) + 1))
    length_scopes, iso_scopes = build_scopes(lengths, iso_lengths)
    for scope, groups in length_scopes.items():
        title = title_for(scope)
        bar_plot(groups, observed_lengths, title, f"cdrh3_pooled_{scope}_bar.png")
        line_plot(groups, observed_lengths, title, f"cdrh3_pooled_{scope}_line.png")
        stacked_isotype_plot(iso_scopes[scope], observed_lengths,
                              title + " by isotype",
                              f"cdrh3_isotype_pooled_{scope}_stacked_bar.png")
    write_tables(length_scopes, iso_scopes, observed_lengths)
    with (HERE / "README.txt").open("w") as h:
        h.write(f"Input: {FASTA.name}\nSequences analyzed: {parsed:,}\nLength range: {observed_lengths[0]}-{observed_lengths[-1]} aa\nReplicates a and b are pooled and absent as a factor. Each curve/bar group is normalized independently: 100 * sequences_at_length/group_total. Grouped bars and lines use fixed muted contrasting group colors.\n")
    with (ISO_OUT / "README.txt").open("w") as h:
        h.write(f"Input: {FASTA.name}\nTotal sequences: {parsed:,}\nThree-isotype sequences: {parsed-noiso:,}\nNoIso excluded: {noiso:,}\nReplicates are pooled. Each subplot is a stacked distribution across CDRH3 lengths and IgA/IgG/IgM; all stacked segments across all lengths sum to 100% of that group. Colors: IgA light blue, IgG soft orange, IgM soft green.\n")
    print(f"Sequences={parsed:,}; length range={observed_lengths[0]}-{observed_lengths[-1]}; NoIso={noiso:,}")


if __name__ == "__main__":
    main()
