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
    with (HERE / "targeted_pooled_replicate_diversity_values.txt").open() as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    with (HERE / "targeted_pooled_replicate_diversity_tests.txt").open() as f:
        tests = {(r["comparison"], r["metric"]): float(r["p_value"])
                 for r in csv.DictReader(f, delimiter="\t")}
    for comparison, (groups, labels) in [("DPP1_vs_DPP2", LAYOUTS["DPP1_vs_DPP2"])]:
        selected = [r for r in rows if r["comparison"] == comparison]
        lookup = {(r["animal"], r["group"]): r for r in selected}
        fig, axes = plt.subplots(1, 2, figsize=(22, 11))
        for ax, (metric, ylabel) in zip(axes, PANELS):
            vals = []
            for animal, color in COLORS.items():
                vector = [float(lookup[(animal, g)][metric]) for g in groups]
                vals.extend(vector)
                ax.plot([0, 1], vector, marker="o", linestyle="None",
                        markersize=12, color=color, label=f"Animal {animal}")
            low, high = min(vals), max(vals)
            span = high - low or .01
            y, height = high + .12 * span, .035 * span
            p = tests[(comparison, metric)]
            ax.plot([0, 0, 1, 1], [y, y+height, y+height, y], color="#333333", linewidth=1)
            ax.text(.5, y+height, f"{stars(p)} (p = {p:g})", ha="center", va="bottom", fontweight="bold")
            ax.set_ylim(low-.1*span, high+.34*span)
            ax.set_xlim(-.25, 1.25)
            ax.set_xticks([0, 1], labels, fontweight="bold")
            ax.set_ylabel(ylabel, fontsize=23, fontweight="bold", labelpad=14)
            ax.set_title(ylabel.split(" (")[0], fontsize=23, fontweight="bold", pad=8)
            ax.grid(alpha=.2)
            ax.set_axisbelow(True)
            ax.ticklabel_format(axis="y", style="plain", useOffset=False)
        handles, names = axes[0].get_legend_handles_labels()
        fig.legend(handles, names, loc="lower center", bbox_to_anchor=(.5, .015),
                   ncol=3, frameon=False, prop={"size":23,"weight":"bold"})
        fig.suptitle(f"{labels[0]} versus {labels[1]}: exact CDRH3 diversity", fontsize=23, fontweight="bold", y=.98)
        depth = int(selected[0]["comparison_common_rarefaction_depth_reads"])
        fig.text(.5, .925, f"Replicates A+B pooled; rarefied to {depth:,} reads per sample; 3 animals", ha="center")
        fig.text(.5, .875, "Two-sided paired Wilcoxon; unadjusted p-values; ns: p ≥ 0.05; * p<0.05, ** p<0.01, *** p<0.001", ha="center", fontsize=23)
        fig.tight_layout(rect=(0, .09, 1, .83), w_pad=3)
        from matplotlib.text import Text
        fig.canvas.draw()
        for text in fig.findobj(match=Text):
            text.set_fontsize(23)
            text.set_fontweight("bold")
        fig.tight_layout(rect=(0, .11, 1, .83), w_pad=4)
        fig.canvas.draw()
        assert all(t.get_fontsize()==23 and t.get_fontweight()=="bold"
                   for t in fig.findobj(match=Text) if t.get_text())
        stem = HERE / f"{comparison}_pooled_replicates_shannon_simpson_dots_significance"
        for ext in (".png", ".pdf"):
            import shutil
            original = stem.with_suffix(ext)
            backup = stem.with_name(stem.name+"_before_font23").with_suffix(ext)
            if original.exists() and not backup.exists(): shutil.copy2(original, backup)
            fig.savefig(stem.with_suffix(ext), dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(stem.name, flush=True)
if __name__ == "__main__":
    main()
