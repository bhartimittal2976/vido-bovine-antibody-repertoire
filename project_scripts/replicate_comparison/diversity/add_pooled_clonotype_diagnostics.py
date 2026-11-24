#!/usr/bin/env python3
"""Add pooled-replicate clonotype diagnostics; run from the diversity directory."""
import csv
import gzip
import sys
from pathlib import Path
import numpy as np
from scipy.special import gammaln
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import analyze_pbmc_pooled_replicate_diversity_by_day as pb
import analyze_d51_tissue_pooled_replicate_diversity as ti
ANIMALS = pb.ANIMALS
COLORS = pb.COLORS
REPS = 100
SEED = 20260914


def write_csv(path, rows):
    with path.open('w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def expected_richness(counts, depths):
    abundance, frequency = np.unique(counts, return_counts=True)
    total = int(counts.sum())
    result = []
    for depth in depths:
        if depth in (0, 1):
            result.append(float(depth))
            continue
        logmiss = (gammaln(total-abundance+1)-gammaln(total-abundance-depth+1)
                   -gammaln(total+1)+gammaln(total-depth+1))
        logmiss = np.where(total-abundance < depth, -np.inf, np.minimum(logmiss, 0))
        result.append(float(np.sum(frequency * -np.expm1(logmiss))))
    result = np.array(result)
    assert np.all(np.diff(result) >= -1e-5)
    assert np.all(result <= np.minimum(depths, len(counts)) + 1e-4)
    return result


def save(fig, out, name, title):
    fig.suptitle(title, fontsize=16, fontweight='bold')
    fig.tight_layout(rect=(0, 0, 1, .94))
    for ext in ('png', 'pdf'):
        fig.savefig(out / f'{name}.{ext}', dpi=220, bbox_inches='tight')
    plt.close(fig)


def curve_plot(data, groups, out, prefix, kind, by_animal, depth):
    panels = ANIMALS if by_animal else groups
    lines = groups if by_animal else ANIMALS
    ncols = min(3, len(panels))
    nrows = (len(panels)+ncols-1)//ncols
    fig, axes = plt.subplots(nrows, ncols, figsize=(6*ncols, 4.7*nrows), squeeze=False)
    colors = dict(zip(groups, plt.get_cmap('tab10').colors)) if by_animal else COLORS
    for ax, panel in zip(axes.flat, panels):
        for line in lines:
            key = (panel, line) if by_animal else (line, panel)
            x, y = data[key][kind]
            ax.plot(x, y, color=colors[line], lw=1.6,
                    label=line if by_animal else f'Animal {line}')
        ax.set_title(f'Animal {panel}' if by_animal else panel, fontweight='bold')
        if kind == 'rank':
            ax.set(xscale='log', yscale='log', xlabel='Clonotype rank', ylabel='Relative abundance')
        else:
            ax.set(xlabel='Sequences sampled', ylabel='Expected exact CDRH3 richness')
        ax.grid(alpha=.18)
        ax.legend(frameon=False, fontsize=9)
    for ax in list(axes.flat)[len(panels):]:
        ax.set_visible(False)
    view = 'by_animal' if by_animal else 'by_group'
    subtitle = 'Raw pooled replicates' if kind == 'rank' else f'Common depth range: 0–{depth:,} sequences'
    save(fig, out, f'{prefix}_{kind}_curves_{view}', f'{prefix.replace("_", " ")} | {subtitle}')


def top_plot(data, groups, out, prefix, depth, by_animal):
    fig, axes = plt.subplots(1, 3, figsize=(18, 5.8))
    cats = ANIMALS if by_animal else groups
    lines = groups if by_animal else ANIMALS
    colors = dict(zip(groups, plt.get_cmap('tab10').colors)) if by_animal else COLORS
    x = np.arange(len(cats))
    for j, (ax, top) in enumerate(zip(axes, (1, 10, 100))):
        for line in lines:
            keys = [(cat, line) if by_animal else (line, cat) for cat in cats]
            means = [100*data[k]['mean'][j] for k in keys]
            sd = [100*data[k]['sd'][j] for k in keys]
            ax.errorbar(x, means, yerr=sd, marker='o', capsize=3, lw=1.7,
                        color=colors[line], label=line if by_animal else f'Animal {line}')
        ax.set_xticks(x, cats, rotation=25)
        ax.set_xlabel('Animal' if by_animal else ('PBMC day' if prefix == 'PBMC_days' else 'Tissue / timepoint'))
        ax.set_ylabel('Percent of sequences')
        ax.set_title(f'Top {top} clonotypes', fontweight='bold')
        ax.set_ylim(bottom=0)
        ax.grid(axis='y', alpha=.2)
    axes[-1].legend(frameon=False, fontsize=9)
    save(fig, out, f'{prefix}_top_1_10_100_{"by_animal" if by_animal else "by_group"}',
         f'{prefix.replace("_", " ")} | Rarefied n={depth:,}; mean ± subsampling SD ({REPS} draws)')


def analyze(pooled, groups, out, prefix, depth, cache):
    data, rows, curves = {}, [], []
    depths = np.unique(np.r_[0, 1, np.linspace(1, depth, 80, dtype=int)])
    with gzip.open(out / f'{prefix}_rank_abundance.csv.gz', 'wt', newline='') as f:
        w = csv.writer(f)
        w.writerow(['animal', 'group', 'rank', 'clone_id', 'raw_count', 'relative_abundance'])
        for ai, animal in enumerate(ANIMALS):
            for group in groups:
                ids = np.asarray(pooled[(animal, group)], dtype=np.uint32)
                clone_ids, counts = np.unique(ids, return_counts=True)
                assert len(ids) >= depth and counts.sum() == len(ids)
                order = np.lexsort((clone_ids, -counts))
                counts, clone_ids = counts[order], clone_ids[order]
                p = counts / counts.sum()
                cache_key = (animal, group, depth)
                if cache_key not in cache:
                    # Stable across layouts: shared tissues reuse the same subsamples.
                    seed = SEED + ai*1000 + sum((i+1)*ord(c) for i,c in enumerate(group))
                    rng = np.random.default_rng(seed)
                    vals = []
                    for _ in range(REPS):
                        draw = rng.multivariate_hypergeometric(counts, depth)
                        assert draw.sum() == depth
                        ranked = np.sort(draw)[::-1] / depth
                        vals.append([ranked[:q].sum() for q in (1,10,100)])
                    cache[cache_key] = (np.mean(vals, axis=0), np.std(vals, axis=0, ddof=1), seed)
                mean, sd, seed = cache[cache_key]
                richness = expected_richness(counts, depths)
                assert abs(expected_richness(counts, [len(ids)])[0]-len(counts)) < 1e-5
                assert np.isclose(p.sum(), 1)
                assert np.all(np.diff(mean) >= 0) and np.all(mean <= 1+1e-10)
                data[(animal, group)] = {'rank': (np.arange(1,len(p)+1), p),
                                         'rarefaction': (depths, richness), 'mean': mean, 'sd': sd}
                row = dict(animal=animal, group=group, raw_sequences=len(ids), raw_richness=len(counts),
                           rarefaction_depth=depth, subsamples=REPS, seed=seed)
                for i, q in enumerate((1,10,100)):
                    row.update({f'raw_top{q}_fraction': p[:q].sum(),
                                f'rarefied_top{q}_fraction_mean': mean[i], f'rarefied_top{q}_fraction_sd': sd[i]})
                rows.append(row)
                curves.extend(dict(animal=animal, group=group, depth=int(d), expected_richness=r) for d,r in zip(depths,richness))
                w.writerows((animal,group,rank,int(cid),int(c),float(fr)) for rank,(cid,c,fr) in enumerate(zip(clone_ids,counts,p),1))
    write_csv(out / f'{prefix}_top_clonotype_metrics.csv', rows)
    write_csv(out / f'{prefix}_rarefaction_curves.csv', curves)
    for by_animal in (False, True):
        for kind in ('rank', 'rarefaction'):
            curve_plot(data, groups, out, prefix, kind, by_animal, depth)
        top_plot(data, groups, out, prefix, depth, by_animal)
    (out / f'{prefix}_clonotype_diagnostics_README.txt').write_text(
        f'Input: {pb.source.FASTA}\nExact CDRH3 amino-acid sequences define clones; isotypes pooled.\n'
        'Replicates A+B pooled within each animal and day/tissue; biological animals remain separate.\n'
        'DPP pooled combines DPP1+DPP2 within animal before analysis.\n'
        f'Common depth: {depth:,}; top metrics use {REPS} draws without replacement.\n'
        'Top 1/10/100 are cumulative fractions of the most abundant clones, reranked in each draw.\n'
        'Error bars show subsampling SD, not biological variation or confidence intervals.\n'
        'Rarefaction is analytical expected richness: sum_i [1 - choose(N-count_i,n)/choose(N,n)].\n'
        'Curves cover the common comparable depth range. Rank curves use all raw pooled reads, log-log axes.\n'
        'by_group panels compare animals within each day/tissue; by_animal panels compare days/tissues within animal.\n'
        'Top plots show both group-on-x and animal-on-x views. CSV fractions are 0–1; top plots show percent.\n'
        'Rank CSV includes every clone; clone_id is the zero-based first-appearance ID from the source FASTA scan.\n'
        'Reproduce: python add_pooled_clonotype_diagnostics.py (in parent diversity directory).\n')
    print(f'Completed {prefix}: {len(rows)} repertoires, depth {depth:,}', flush=True)


def main():
    records, unique, reads = pb.source.scan_fasta()
    print(f'Scanned {records:,} records, {unique:,} clones', flush=True)
    pooled = {(a,d): np.concatenate([np.asarray(reads[(a,'PBMC',d,r)], dtype=np.uint32) for r in ('a','b')]) for a in ANIMALS for d in pb.DAYS}
    analyze(pooled, pb.DAYS, pb.OUT, 'PBMC_days', min(map(len,pooled.values())), {})
    base = ti.pool_base_tissues(reads)
    depth = min(map(len,base.values()))
    for a in ANIMALS:
        base[(a,'DPP pooled')] = np.concatenate([base[(a,'DPP1')],base[(a,'DPP2')]])
    cache = {}
    for layout, groups in ti.LAYOUTS.items():
        analyze(base, groups, ti.OUT, f'D51_tissues_{layout}', depth, cache)


if __name__ == '__main__':
    main()
