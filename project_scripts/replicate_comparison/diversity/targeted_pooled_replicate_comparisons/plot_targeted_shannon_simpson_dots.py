"""Plot saved rarefied diversity values without modifying earlier figures."""
from pathlib import Path
import csv
import hashlib
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
COLORS = {"47": "#1F77B4", "48": "#F28E2B", "49": "#59A14F"}
PANELS = (("shannon", "Shannon diversity (H)"), ("simpson_1_minus_D", "Simpson diversity (1 − D)"))
LAYOUTS = {
    "CPP_vs_CPPdofS": (("second", "first"), ("CPP D30", "CPP D51")),
    "DPP1_vs_DPP2": (("first", "second"), ("DPP1 D51", "DPP2 D51")),
    "ILN_vs_JLN": (("first", "second"), ("ILN D51", "JLN D51")),
}
def stars(p):
    return "***" if p < .001 else "**" if p < .01 else "*" if p < .05 else "ns"

def main():
    old = {f: hashlib.sha256(f.read_bytes()).hexdigest() for f in HERE.iterdir()
           if f.is_file() and f.suffix in (".png", ".pdf", ".txt") and "_dots_significance" not in f.name}
    with (HERE / "targeted_pooled_replicate_diversity_values.txt").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (HERE / "targeted_pooled_replicate_diversity_tests.txt").open() as f:
        tests = {(r["comparison"], r["metric"]): float(r["p_value"])
                 for r in csv.DictReader(f, delimiter="\t")}
    for comparison, (groups, labels) in LAYOUTS.items():
        selected = [r for r in rows if r["comparison"] == comparison]
        lookup = {(r["animal"], r["group"]): r for r in selected}
        fig, axes = plt.subplots(1, 2, figsize=(14, 7))
        for ax, (metric, ylabel) in zip(axes, PANELS):
            vals = []
            for animal, color in COLORS.items():
                vector = [float(lookup[(animal, g)][metric]) for g in groups]
                vals.extend(vector)
                ax.plot([0, 1], vector, marker="o", linestyle="None",
                        markersize=8, color=color, label=f"Animal {animal}")
            low, high = min(vals), max(vals)
            span = high - low or .01
            y, height = high + .12 * span, .035 * span
            p = tests[(comparison, metric)]
            ax.plot([0, 0, 1, 1], [y, y+height, y+height, y], color="#333333", linewidth=1)
            ax.text(.5, y+height, f"{stars(p)} (p = {p:g})", ha="center", va="bottom", fontweight="bold")
            ax.set_ylim(low-.1*span, high+.34*span)
            ax.set_xlim(-.25, 1.25)
            ax.set_xticks([0, 1], labels, fontweight="bold")
            ax.set_ylabel(ylabel, fontweight="bold")
            ax.set_title(ylabel.split(" (")[0], fontweight="bold")
            ax.grid(alpha=.2)
            ax.set_axisbelow(True)
            ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        handles, names = axes[0].get_legend_handles_labels()
        fig.legend(handles, names, loc="center left", bbox_to_anchor=(.89, .5), frameon=False)
        fig.suptitle(f"{labels[0]} versus {labels[1]}: exact CDRH3 diversity", fontsize=17, fontweight="bold", y=.98)
        depth = int(selected[0]["comparison_common_rarefaction_depth_reads"])
        fig.text(.5, .925, f"Replicates A+B pooled; rarefied to {depth:,} reads per sample; 3 animals", ha="center")
        fig.text(.5, .875, "Two-sided paired Wilcoxon; unadjusted p-values; ns: p ≥ 0.05; * p<0.05, ** p<0.01, *** p<0.001", ha="center", fontsize=10)
        fig.tight_layout(rect=(0, 0, .89, .83), w_pad=2)
        stem = HERE / f"{comparison}_pooled_replicates_shannon_simpson_dots_significance"
        for ext in (".png", ".pdf"):
            fig.savefig(stem.with_suffix(ext), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(stem.name, flush=True)
    assert all(hashlib.sha256(f.read_bytes()).hexdigest() == h for f, h in old.items())
    print("Verified earlier figures and source tables unchanged.")
if __name__ == "__main__":
    main()
