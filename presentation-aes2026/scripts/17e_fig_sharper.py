"""Figure for the sharper partitions of the neutrophil-count PRS."""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = pathlib.Path("/path/to/project/outputs/immune_prs"); FIG = pathlib.Path("/path/to/project/outputs/figures")
A = pd.read_csv(O / "17c_partition_sharper.csv"); A["block"] = np.where(A.set.str.startswith("CellType"), "Siletti cell-type-specific (top decile)", "GTEx tissue specificity"); B = pd.read_csv(O / "17d_partition_hmagma.csv"); B["block"] = "H-MAGMA adult-brain SNP-to-gene mapping"
R = pd.concat([A, B]); LAB = {"Brain_enhanced_4xMeanNonBrain": "Brain-enhanced (>= 4x mean non-brain; 17 % of SNPs)", "Brain_enriched_strict_4xMaxNonBrain": "Brain-enriched, strict (>= 4x max non-brain)", "Blood_enhanced_4xMeanOther": "Blood-enhanced (>= 4x mean other)", "CellType_Microglia": "Microglia", "CellType_CNSmacrophage": "CNS macrophage", "CellType_Astrocyte": "Astrocyte", "CellType_Oligodendrocyte": "Oligodendrocyte", "CellType_OPC": "OPC", "CellType_Vascular": "Vascular", "CellType_NeuronExcitatory": "Excitatory neuron", "CellType_NeuronInhibitory": "Inhibitory neuron"}
for s in B.set: LAB[s] = s.replace("HMAGMA_", "").replace("_275", " (curated)").replace("CellType_", "Siletti ").replace("_", " ")
blocks = ["GTEx tissue specificity", "Siletti cell-type-specific (top decile)", "H-MAGMA adult-brain SNP-to-gene mapping"]; rows = []
for b in blocks:
    rows.append(("__h__", b)); rows += [("set", s) for s in R[R.block == b].set]
n = len(rows); fig, axes = plt.subplots(1, 2, figsize=(9, 0.27 * n + 1.6), sharey=True, gridspec_kw=dict(left=0.37, right=0.98, top=0.88, bottom=0.1, wspace=0.1))
for ax, (eff, zc, pc, comp, title, xl) in zip(axes, [("hr_in", "z_in", "p_comp_modelB", "hr_comp", "Model B relapse hazard (DR, n 105)", "in-set HR per SD"), ("or_occ_in", "z_occ_in", "p_comp_occ", "or_occ_comp", "Fraction of follow-up ongoing (all, n 207)", "in-set OR per SD")]):
    for i, (kind, name) in enumerate(rows):
        y = n - 1 - i
        if kind == "__h__":
            ax.axhspan(y - 0.5, y + 0.5, color="#f3f3f3", lw=0, zorder=0)
            if ax is axes[0]: ax.text(-0.02, y, name, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7, weight="bold")
            continue
        r = R[R.set == name].iloc[0]; est = np.log(r[eff]); se = abs(est / r[zc]) if r[zc] != 0 else 0; lo, hi = np.exp(est - 1.96 * se), np.exp(est + 1.96 * se); sig = (not pd.isna(r[pc])) and r[pc] < .05
        ax.plot([lo, hi], [y, y], color="#2171b5", lw=1); ax.plot(r[eff], y, "o", mfc="#2171b5" if sig else "white", mec="#2171b5", ms=3.6, mew=0.9); ax.plot(r[comp], y, "|", color="#999", ms=7, mew=1.2)
        if ax is axes[0]: ax.text(-0.02, y, LAB.get(name, name), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.8)
    ax.set_xscale("log"); ax.set_xlim(0.7, 1.7); ax.set_xticks([0.7, 0.85, 1, 1.2, 1.4, 1.6]); ax.set_xticklabels(["0.7", "0.85", "1", "1.2", "1.4", "1.6"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.axvline(1, ls=":", color="#777", lw=0.7); ax.set_xlabel(xl); ax.set_title(title, loc="left", fontsize=8, weight="bold"); ax.set_ylim(-0.6, n - 0.4); ax.set_yticks([])
axes[0].spines["left"].set_visible(False)
h = [plt.Line2D([], [], color="#2171b5", marker="o", mfc="white", ls="-", ms=3.6, label="in-set score (filled: gene-matched competitive p < .05, uncorrected)"), plt.Line2D([], [], color="#999", marker="|", ls="", ms=7, mew=1.2, label="complement (full score minus MHC minus set)")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.37, 0.975), ncol=1, frameon=False, fontsize=7); fig.suptitle("Neutrophil-count PRS: tissue, cell-type and brain-chromatin partitions (17c, 17d)", x=0.37, ha="left", y=0.995, fontsize=9, weight="bold")
fig.savefig(FIG / "fig_immune_neutrophil_partition_sharper.png", dpi=300); fig.savefig(FIG / "fig_immune_neutrophil_partition_sharper.pdf"); print("written")
