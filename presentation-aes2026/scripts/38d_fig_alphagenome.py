"""Figure for the AlphaGenome variant-effect partition of the neutrophil-count PRS (reads outputs/immune_prs/38c_partition.csv)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; R = pd.read_csv(O + "immune_prs/38c_partition.csv").set_index("set")
ROWS = [("hdr", "Primary: matched histone marks, top quartile"), ("Neut_only", "Neutrophil only"), ("Prog_only", "Progenitor only"), ("Both", "Both"), ("Neither", "Neither (reference)"),
        ("hdr", "Top decile"), ("Neut_only_decile", "Neutrophil only"), ("Prog_only_decile", "Progenitor only"), ("Both_decile", "Both"),
        ("hdr", "All tracks (histone + CAGE / DNase)"), ("Neut_only_alltracks", "Neutrophil only"), ("Prog_only_alltracks", "Progenitor only"), ("Both_alltracks", "Both"),
        ("hdr", "Control cell types, active there only"), ("Control_mono_only", "CD14+ monocyte"), ("Control_lymph_only", "B cell or CD4+ T cell"), ("Control_k562_only", "K562"), ("Control_hep_only", "Hepatocyte"),
        ("hdr", "Any tissue, largest predicted effect"), ("Generic_top_quartile", "Top quartile"), ("Generic_bottom_half", "Bottom half")]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 5.2), sharey=True); fig.subplots_adjust(left=0.27, right=0.835, top=0.93, bottom=0.09, wspace=0.85); pf = lambda p: ("<.001" if p < .001 else (f"{p:.3f}" if p < .01 else f"{p:.2f}")).replace("0.", ".")
for ax, (e, l, h, ps, ttl) in zip(axs, [("hr_in", "hr_lo", "hr_hi", "p_shift_B", "Relapse, HR per SD"), ("or_in", "or_lo", "or_hi", "p_shift_O", "Time with ongoing seizures, OR per SD")]):
    ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.7)
    for i, (k, lab) in enumerate(ROWS):
        if k == "hdr":
            if ax is axs[0]: ax.text(-0.98, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.8, weight="bold")
            continue
        r = R.loc[k]; prim = r.family == "primary"; col = "#b2182b" if prim else "#555"; ax.plot([r[l], r[h]], [i, i], color=col, lw=1.1); ax.plot(r[e], i, "s", ms=3.8, color=col, mfc=col if r[ps] < .05 else "white")
        ax.text(1.03, i, f"{r[e]:.2f} ({r[l]:.2f}-{r[h]:.2f})   {pf(r[ps])}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.9)
        if ax is axs[0]: ax.text(-0.93, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.5); ax.text(-0.06, i, f"{int(r.n_snps):,}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=5.9, color="#555")
    ax.text(1.03, -1.1, "Estimate (95% CI)   P", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.9, color="#555")
    ax.set_ylim(len(ROWS) - 0.4, -1.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(0.78, 1.75); ax.set_xticks([0.8, 1, 1.25, 1.6]); ax.set_xticklabels(["0.8", "1", "1.25", "1.6"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_title(ttl, fontsize=7.6, weight="bold", loc="left")
axs[0].text(-0.06, -1.1, "SNPs", transform=axs[0].get_yaxis_transform(), ha="right", va="center", fontsize=5.9, color="#555")
fig.text(0.5, 0.012, "Sets are among the 50,000 highest-variance variants of the score, defined by AlphaGenome predicted effect. Competitive P: 1,000 shifted annotations; filled, P < .05.\nPrespecified threshold for the three primary sets, P < .0167. Drug-resistant patients (relapse) and all patients adjusted for drug resistance (time ongoing).", ha="center", fontsize=5.8, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_neutrophil_alphagenome_partition.{ext}", dpi=300)
print("ok")
