#!/usr/bin/env python3
"""Ultralong single-cell CDRH3 prevalence by tissue, animal and isotype."""
import csv
import re
from collections import Counter
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Patch


ROOT = Path(__file__).resolve().parent.parent
FASTA = ROOT / 'all_vido_sc_cdrh3.fasta'
OUT = Path(__file__).resolve().parent
MIN_LENGTH = 40
ANIMALS = ('47', '48', '49')
TISSUES = ('CPP', 'DPP')
ISOTYPES = ('IgA', 'IgG', 'IgM', 'NoIso')
TISSUE_LABELS = {'CPP': 'scCPP', 'DPP': 'scDPP1'}
RX = re.compile(r'^vidosc_(47|48|49)-(CPP[12]|DPP[12])_.+?_(IgA|IgG|IgM|NoIso)_IGHV', re.I)
PALETTES = {
    '47': {'IgA': '#4A90C3', 'IgG': '#83B6D8', 'IgM': '#C9E1EF', 'NoIso': '#E8F3F9'},
    '48': {'IgA': '#F3A45A', 'IgG': '#F8C18A', 'IgM': '#FCE1C3', 'NoIso': '#FFF1E3'},
    '49': {'IgA': '#74B66C', 'IgG': '#A3D19C', 'IgM': '#D1EBCB', 'NoIso': '#ECF7E9'},
    'pooled': {'IgA': '#8E197B', 'IgG': '#C45A9F', 'IgM': '#E6A0C9', 'NoIso': '#F6DCEB'},
}
TITLE_COLORS = {'47': '#2E76A8', '48': '#D97722', '49': '#4B9345'}
NON_UL = '#E6E6E6'


def read_counts():
    all_counts = Counter()
    ul_counts = Counter()
    bad = empty = 0
    header = None
    pieces = []

    def add_record(header, pieces):
        nonlocal bad, empty
        match = RX.search(header)
        if not match:
            bad += 1
            return
        sequence = ''.join(pieces)
        if not sequence:
            empty += 1
            return
        animal, source, isotype = match.groups()
        tissue = 'CPP' if source.upper().startswith('CPP') else 'DPP'
        isotype = 'NoIso' if isotype.lower() == 'noiso' else 'Ig' + isotype[-1].upper()
        key = (animal, tissue, isotype)
        all_counts[key] += 1
        if len(sequence) >= MIN_LENGTH:
            ul_counts[key] += 1

    with FASTA.open() as handle:
        for raw in handle:
            line = raw.strip()
            if not line:
                continue
            if line.startswith('>'):
                if header is not None:
                    add_record(header, pieces)
                header, pieces = line[1:], []
            else:
                pieces.append(line)
    if header is not None:
        add_record(header, pieces)
    if bad or empty:
        raise ValueError(f'Unparsed headers: {bad}; empty sequences: {empty}')
    if len({(a, t) for a, t, _ in all_counts}) != 6:
        raise ValueError('Expected all six animal and tissue groups')
    return all_counts, ul_counts


def group_counts(all_counts, ul_counts, animal, tissue):
    animals = ANIMALS if animal == 'pooled' else (animal,)
    total = sum(all_counts[(a, tissue, iso)] for a in animals for iso in ISOTYPES)
    ul = {iso: sum(ul_counts[(a, tissue, iso)] for a in animals) for iso in ISOTYPES}
    assert total and sum(ul.values()) <= total
    return total, ul


def color_legend(fig, animals, anchor=(.98, .5), fontsize=8):
    handles = [Patch(facecolor=PALETTES[animal][iso])
               for animal in animals for iso in ISOTYPES]
    labels = [f'{animal if animal != "pooled" else "Pooled"} · {iso}'
              for animal in animals for iso in ISOTYPES]
    fig.legend(handles, labels, title='UL isotype', loc='center left',
               bbox_to_anchor=anchor, frameon=False, fontsize=fontsize)


def bar_chart(groups, all_counts, ul_counts, name, title, animal_legend):
    fig, ax = plt.subplots(figsize=(max(8, 1.5 * len(groups) + 3.5), 6.5))
    x = np.arange(len(groups))
    bottoms = np.zeros(len(groups))
    for iso in ISOTYPES:
        values = []
        colors = []
        for animal, tissue in groups:
            total, ul = group_counts(all_counts, ul_counts, animal, tissue)
            values.append(100 * ul[iso] / total)
            colors.append(PALETTES[animal][iso])
        ax.bar(x, values, bottom=bottoms, width=.64, color=colors,
               edgecolor='white', linewidth=.5)
        bottoms += values
    for xpos, percent in zip(x, bottoms):
        ax.text(xpos, percent + max(bottoms) * .025,
                f'{percent:.2f}%', ha='center', va='bottom', fontweight='bold')
    labels = [TISSUE_LABELS[t] if a == 'pooled' else f'Animal {a}\n{TISSUE_LABELS[t]}'
              for a, t in groups]
    ax.set_xticks(x, labels, fontweight='bold')
    for tick, (animal, _) in zip(ax.get_xticklabels(), groups):
        if animal in TITLE_COLORS:
            tick.set_color(TITLE_COLORS[animal])
    ax.set_ylim(0, max(bottoms) * 1.2)
    ax.set_ylabel('UL sequences / all sequences in group (%)', fontweight='bold')
    ax.set_title(title, fontsize=15, fontweight='bold')
    ax.grid(axis='y', alpha=.2)
    ax.set_axisbelow(True)
    ax.spines[['top', 'right']].set_visible(False)
    color_legend(fig, animal_legend, anchor=(.86, .5), fontsize=8)
    fig.tight_layout(rect=(0, 0, .84, .95))
    fig.savefig(OUT / name, dpi=300, bbox_inches='tight')
    plt.close(fig)


def pie_chart(groups, all_counts, ul_counts, name, title, shape, animal_legend):
    rows, cols = shape
    fig, axes = plt.subplots(rows, cols, figsize=(5.2 * cols, 4.4 * rows), squeeze=False)
    for ax, (animal, tissue) in zip(axes.flat, groups):
        total, ul = group_counts(all_counts, ul_counts, animal, tissue)
        ul_total = sum(ul.values())
        values = [total - ul_total] + [ul[iso] for iso in ISOTYPES]
        colors = [NON_UL] + [PALETTES[animal][iso] for iso in ISOTYPES]
        ax.pie(values, colors=colors, startangle=90, counterclock=False,
               wedgeprops={'width': .42, 'edgecolor': 'white', 'linewidth': .6})
        ax.text(0, 0, f'UL\n{100 * ul_total / total:.2f}%',
                ha='center', va='center', fontsize=11, fontweight='bold')
        label = TISSUE_LABELS[tissue] if animal == 'pooled' else f'Animal {animal}, {TISSUE_LABELS[tissue]}'
        ax.set_title(label, fontsize=11, fontweight='bold',
                     color=TITLE_COLORS.get(animal, 'black'))
        ax.axis('equal')
    for ax in axes.flat[len(groups):]:
        ax.axis('off')
    handles = [Patch(facecolor=NON_UL)]
    labels = ['Not UL']
    handles += [Patch(facecolor=PALETTES[a][iso]) for a in animal_legend for iso in ISOTYPES]
    labels += [f'UL {iso}' if a == "pooled" else f'{a} · UL {iso}'
               for a in animal_legend for iso in ISOTYPES]
    pooled_layout = tuple(animal_legend) == ('pooled',)
    legend_x = .82 if pooled_layout else .86
    fig.legend(handles, labels, loc='center left',
               bbox_to_anchor=(legend_x, .5), frameon=False, fontsize=8)
    fig.suptitle(title, fontsize=15, fontweight='bold')
    fig.text(.5, .025, 'Each pie includes all sequences in its group; UL is CDRH3 ≥40 aa.',
             ha='center', fontsize=9)
    fig.tight_layout(rect=(0, .04, .87 if pooled_layout else .89, .94))
    fig.subplots_adjust(wspace=-.18 if pooled_layout else .08, hspace=.18)
    fig.savefig(OUT / name, dpi=300, bbox_inches='tight')
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    all_counts, ul_counts = read_counts()
    with (OUT / 'ul_sc_isotype_counts.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['animal', 'tissue', 'isotype', 'all_sequences', 'ul_sequences',
                         'ul_percent_of_animal_tissue_total'])
        for animal in ANIMALS:
            for tissue in TISSUES:
                total, _ = group_counts(all_counts, ul_counts, animal, tissue)
                for iso in ISOTYPES:
                    writer.writerow([animal, TISSUE_LABELS[tissue], iso,
                                     all_counts[(animal, tissue, iso)],
                                     ul_counts[(animal, tissue, iso)],
                                     f'{100 * ul_counts[(animal, tissue, iso)] / total:.8f}'])
    with (OUT / 'ul_sc_group_summary.csv').open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['animal', 'tissue', 'all_sequences', 'ul_sequences', 'ul_percent_of_all_sequences'])
        for animal in ('pooled', *ANIMALS):
            for tissue in TISSUES:
                total, ul = group_counts(all_counts, ul_counts, animal, tissue)
                writer.writerow([animal, TISSUE_LABELS[tissue], total, sum(ul.values()),
                                 f'{100 * sum(ul.values()) / total:.8f}'])

    pooled = [('pooled', t) for t in TISSUES]
    all_groups = [(a, t) for a in ANIMALS for t in TISSUES]
    bar_chart(pooled, all_counts, ul_counts, 'ul_sc_CPP_vs_DPP1_isotype_bar.png',
              'Ultralong CDRH3 by isotype: scCPP versus scDPP1', ('pooled',))
    pie_chart(pooled, all_counts, ul_counts, 'ul_sc_CPP_vs_DPP1_isotype_pie.png',
              'Ultralong CDRH3: scCPP versus scDPP1', (1, 2), ('pooled',))
    bar_chart(all_groups, all_counts, ul_counts, 'ul_sc_by_animal_tissue_isotype_bar.png',
              'Ultralong CDRH3 by animal, tissue and isotype', ANIMALS)
    pie_chart(all_groups, all_counts, ul_counts, 'ul_sc_by_animal_tissue_isotype_pie.png',
              'Ultralong CDRH3 by animal and tissue', (3, 2), ANIMALS)
    pie_chart(all_groups, all_counts, ul_counts,
              'ul_sc_3_animals_CPP_vs_DPP1_isotype_pie_grid.png',
              'Ultralong CDRH3 by animal and tissue', (3, 2), ANIMALS)
    for animal in ANIMALS:
        groups = [(animal, t) for t in TISSUES]
        bar_chart(groups, all_counts, ul_counts, f'ul_sc_animal{animal}_CPP_vs_DPP1_isotype_bar.png',
                  f'Animal {animal}: ultralong CDRH3 by isotype', (animal,))
        pie_chart(groups, all_counts, ul_counts, f'ul_sc_animal{animal}_CPP_vs_DPP1_isotype_pie.png',
                  f'Animal {animal}: ultralong CDRH3', (1, 2), (animal,))
    overall = sum(all_counts.values())
    ul_total = sum(ul_counts.values())
    (OUT / 'README.txt').write_text(
        f'Input: {FASTA.name}. Ultralong (UL) means CDRH3 length ≥{MIN_LENGTH} amino acids.\n'
        f'All sequences: {overall:,}; UL sequences: {ul_total:,} ({100 * ul_total / overall:.4f}%).\n'
        'Replicates 1 and 2 are pooled within animal and tissue. Source DPP samples are displayed as scDPP1.\n'
        'Bars show UL sequences of each isotype divided by all sequences in that animal/tissue group.\n'
        'Pies include non-UL sequences and UL sequences by isotype, so every pie totals 100% of group sequences.\n'
        'Pooled comparisons combine all three animals within each tissue.\n'
    )
    print(f'Created 10 plots in {OUT}; UL {ul_total:,}/{overall:,} ({100 * ul_total / overall:.4f}%).')


if __name__ == '__main__':
    main()
