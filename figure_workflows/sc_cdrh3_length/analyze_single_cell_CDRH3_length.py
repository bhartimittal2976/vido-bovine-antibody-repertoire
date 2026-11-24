#!/usr/bin/env python3
"""CDRH3 amino-acid length percentage-frequency profiles for VIDO single-cell data."""
import csv, os, re
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(os.environ.get("VIDO_SC_ROOT", Path(__file__).parent))
FASTA = ROOT / "all_vido_sc_cdrh3.fasta"
OUT = ROOT / "CDRH3"
ANIMALS = ("47", "48", "49")
TISSUES = ("CPP", "DPP2")
REPS = ("a", "b")
COLOR = "#C51B8A"
ANIMAL_COLORS = {"47": "#1F77B4", "48": "#F28E2B", "49": "#59A14F"}
RX = re.compile(r"^vidosc_(47|48|49)-(CPP[12]|DPP[12])_", re.I)


def fasta_records():
    header, pieces = None, []
    with FASTA.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(pieces)
                header, pieces = line[1:], []
            else:
                pieces.append(line)
        if header is not None:
            yield header, "".join(pieces)


def read_data():
    records, malformed, empty = [], 0, 0
    for header, sequence in fasta_records():
        match = RX.search(header)
        if not match:
            malformed += 1
            continue
        if not sequence:
            empty += 1
            continue
        animal, source = match.groups()
        source = source.upper()
        tissue = "CPP" if source.startswith("CPP") else "DPP2"
        replicate = "a" if source[-1] == "1" else "b"
        records.append((animal, tissue, replicate, len(sequence)))
    return records, malformed, empty


def aggregate(records, fields):
    positions = {"animal": 0, "tissue": 1, "replicate": 2}
    out = defaultdict(Counter)
    for row in records:
        key = tuple(row[positions[field]] for field in fields)
        out[key][row[3]] += 1
    return out


def frequency(counter):
    total = sum(counter.values())
    return {length: 100 * count / total for length, count in counter.items()}


def save_table(data, fields, filename):
    with (OUT / filename).open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow([*fields, "cdrh3_length_aa", "raw_count", "percent_frequency", "group_total"])
        for key in sorted(data):
            total = sum(data[key].values())
            for length in sorted(data[key]):
                writer.writerow([*key, length, data[key][length],
                                 f"{100*data[key][length]/total:.10f}", total])


def style_axis(ax, counter, title, xlim, ymax):
    match = re.search(r"Animal (47|48|49)", title)
    color = ANIMAL_COLORS[match.group(1)] if match else COLOR
    values = frequency(counter)
    lengths = sorted(values)
    ax.bar(lengths, [values[x] for x in lengths], width=.82, color=color,
           edgecolor="white", linewidth=.3)
    ax.set_title(title, fontsize=11, fontweight="bold")
    ax.set_xlim(*xlim)
    ax.set_ylim(0, ymax)
    start = max(0, int(np.ceil(xlim[0] / 5)) * 5)
    ax.set_xticks(np.arange(start, xlim[1] + 1, 5))
    ax.grid(axis="y", alpha=.22)
    ax.set_axisbelow(True)
    for label in (*ax.get_xticklabels(), *ax.get_yticklabels()):
        label.set_fontweight("bold")


def facet_plot(data, ordered, titles, shape, suptitle, filename, xlim):
    ymax = max(max(frequency(data[key]).values()) for key in ordered) * 1.12
    rows, cols = shape
    fig, axes = plt.subplots(rows, cols, figsize=(5.2*cols, 3.8*rows),
                             sharex=True, sharey=True, squeeze=False)
    for ax, key, title in zip(axes.flat, ordered, titles):
        style_axis(ax, data[key], title, xlim, ymax)
    for ax in axes.flat[len(ordered):]:
        ax.axis("off")
    fig.suptitle(suptitle, fontsize=17, fontweight="bold")
    fig.supxlabel("CDRH3 length (aa)", fontsize=13, fontweight="bold")
    fig.supylabel("Frequency (%)", fontsize=13, fontweight="bold")
    fig.tight_layout(rect=(.035, .035, 1, .95))
    fig.savefig(OUT / filename, dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    records, malformed, empty = read_data()
    expected = {(a, t, r) for a in ANIMALS for t in TISSUES for r in REPS}
    full = aggregate(records, ("animal", "tissue", "replicate"))
    missing = expected - set(full)
    if missing or malformed or empty:
        raise ValueError(f"Validation failed: missing={sorted(missing)}, malformed={malformed}, empty={empty}")

    all_lengths = [row[3] for row in records]
    xlim = (min(all_lengths)-.8, max(all_lengths)+.8)
    groupings = {
        "overall": (),
        "tissue": ("tissue",),
        "animal": ("animal",),
        "replicate": ("replicate",),
        "animal_replicate": ("animal", "replicate"),
        "animal_tissue": ("animal", "tissue"),
        "animal_replicate_tissue": ("animal", "replicate", "tissue"),
    }
    data = {name: aggregate(records, fields) for name, fields in groupings.items()}
    for name, fields in groupings.items():
        save_table(data[name], fields, f"single_cell_CDRH3_length_frequency_{name}.csv")

    overall = data["overall"]
    fig, ax = plt.subplots(figsize=(10, 6))
    style_axis(ax, overall[()], "Overall", xlim, max(frequency(overall[()]).values())*1.12)
    ax.set_xlabel("CDRH3 length (aa)", fontweight="bold")
    ax.set_ylabel("Frequency (%)", fontweight="bold")
    fig.suptitle("Single-cell CDRH3 length frequency", fontsize=17, fontweight="bold")
    fig.tight_layout(rect=(0, 0, 1, .94))
    fig.savefig(OUT / "single_cell_CDRH3_length_frequency_overall.png", dpi=300, bbox_inches="tight")
    plt.close(fig)

    facet_plot(data["tissue"], [(t,) for t in TISSUES], ["scCPP", "scDPP1"], (1, 2),
               "Single-cell CDRH3 length frequency by tissue",
               "single_cell_CDRH3_length_frequency_by_tissue_1x2.png", xlim)
    facet_plot(data["animal"], [(a,) for a in ANIMALS], [f"Animal {a}" for a in ANIMALS], (1, 3),
               "Single-cell CDRH3 length frequency by animal",
               "single_cell_CDRH3_length_frequency_by_animal_1x3.png", xlim)
    facet_plot(data["replicate"], [(r,) for r in REPS], [f"Replicate {r}" for r in REPS], (1, 2),
               "Single-cell CDRH3 length frequency by replicate",
               "single_cell_CDRH3_length_frequency_by_replicate_1x2.png", xlim)

    ar_order = [(a, r) for a in ANIMALS for r in REPS]
    facet_plot(data["animal_replicate"], ar_order,
               [f"Animal {a}, replicate {r}" for a, r in ar_order], (3, 2),
               "Single-cell CDRH3 length frequency by animal and replicate",
               "single_cell_CDRH3_length_frequency_by_animal_replicate_3x2.png", xlim)
    at_order = [(a, t) for a in ANIMALS for t in TISSUES]
    facet_plot(data["animal_tissue"], at_order,
               [f"Animal {a}, {'scDPP1' if t == 'DPP2' else 'scCPP'}" for a, t in at_order], (3, 2),
               "Single-cell CDRH3 length frequency by animal and tissue",
               "single_cell_CDRH3_length_frequency_by_animal_tissue_3x2.png", xlim)
    art_order = [(a, r, t) for a in ANIMALS for t in TISSUES for r in REPS]
    facet_plot(data["animal_replicate_tissue"], art_order,
               [f"Animal {a}, {'scDPP1' if t == 'DPP2' else 'scCPP'}, replicate {r}" for a, r, t in art_order], (3, 4),
               "Single-cell CDRH3 length frequency by animal, tissue and replicate",
               "single_cell_CDRH3_length_frequency_by_animal_replicate_tissue_3x4.png", xlim)

    summary_rows = []
    for (animal, tissue, replicate), counts in sorted(full.items()):
        total = sum(counts.values())
        mean = sum(length*count for length, count in counts.items()) / total
        mode = max(sorted(counts), key=lambda length: counts[length])
        summary_rows.append((animal, tissue, replicate, total, mean, mode, min(counts), max(counts)))
    with (OUT / "single_cell_CDRH3_length_sample_summary.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["animal", "tissue", "replicate", "n_sequences", "mean_length_aa",
                         "mode_length_aa", "minimum_length_aa", "maximum_length_aa"])
        for row in summary_rows:
            writer.writerow([*row[:4], f"{row[4]:.4f}", *row[5:]])
    (OUT / "README.txt").write_text(
        f"Input: {FASTA.name}\nIncluded CDRH3 sequences: {len(records):,}; malformed headers: {malformed}; empty sequences: {empty}.\n"
        "Source CPP1/CPP2 is displayed as tissue CPP; source DPP1/DPP is displayed as tissue DPP. "
        "Sample 1 is replicate a and sample 2 is replicate b. CDRH3 length is the number of amino acids "
        "in each FASTA sequence. Percent frequency is normalized independently within every displayed "
        "group. All figures are bar charts saved as 300-dpi PNG files.\n")
    print(f"Created CDRH3 length outputs for {len(records):,} sequences in {OUT}")


if __name__ == "__main__":
    main()
