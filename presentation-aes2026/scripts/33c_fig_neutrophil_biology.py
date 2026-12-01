"""Forest of the neutrophil-biology partition (33b_partition.csv)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
R = pd.read_csv("/path/to/project/outputs/immune_prs/33b_partition.csv").set_index("set")
LAB = [("hdr", "Functional categories"), ("Lineage_transcription", "Lineage transcription"), ("GrowthFactor_proliferation", "Growth-factor signalling, proliferation"), ("Marrow_release_trafficking", "Marrow release, trafficking"), ("Survival_clearance", "Survival, clearance"),
       ("Activation_priming", "Activation, priming"), ("Suppression_inhibitory", "Suppression, inhibitory signalling"), ("Granule_effector", "Granule, effector proteins"), ("Oxidative_burst", "Oxidative burst"), ("NET_formation", "NET formation"), ("Union_curated_categories", "All 9 categories"),
       ("hdr", "Other gene sources"), ("Monogenic_disorders", "Monogenic neutrophil disorders"), ("HPA_neutrophil_enriched", "Neutrophil-enriched expression"), ("Union_all_neutrophil", "All neutrophil genes"),
       ("hdr", "Known neutrophil-count loci"), ("GWAS_loci_500kb", "Within 500 kb of a significant variant"), ("GWAS_loci_250kb", "Within 250 kb of a significant variant")]
fig, axes = plt.subplots(1, 2, figsize=(7.4, 4.5), sharey=True); fig.subplots_adjust(left=0.27, right=0.83, wspace=1.05, top=0.92, bottom=0.12)
for ax, (est, z, pc, ttl, xl, full) in zip(axes, [("hr_in", "z_in", "p_comp_modelB", "A  Relapse hazard, drug-resistant", "HR per SD of in-set score (95% CI)", 1.19), ("or_occ_in", "z_occ_in", "p_comp_occ", "B  Time with ongoing seizures, all", "OR per SD of in-set score (95% CI)", 1.38)]):
    ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.7); ax.axvline(full, color="#b2182b", ls="--", lw=0.7)
    for i, (k, lab) in enumerate(LAB):
        if k == "hdr":
            if ax is axes[0]: ax.text(-0.02, i, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", weight="bold", fontsize=7)
            continue
        b = np.log(R.loc[k, est]); se = abs(b / R.loc[k, z]) if R.loc[k, z] != 0 else np.nan; lo, hi = np.exp(b - 1.96 * se), np.exp(b + 1.96 * se); sig = lo > 1 or hi < 1
        ax.plot([lo, hi], [i, i], color="#2166ac", lw=1.0); ax.plot(np.exp(b), i, "s", ms=3.6, color="#2166ac", mfc="#2166ac" if sig else "white")
        if ax is axes[0]: ax.text(-0.02, i, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.6)
        p = R.loc[k, pc]; ax.text(1.03, i, f"{np.exp(b):.2f} ({lo:.2f}-{hi:.2f})" + (f"  P = {p:.2f}".replace("0.", ".") if pd.notna(p) else ""), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=5.8)
    ax.set_ylim(len(LAB) - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xticks([0.7, 1, 1.4]); ax.set_xticklabels(["0.7", "1", "1.4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlim(0.65, 1.7); ax.set_xlabel(xl); ax.set_title(ttl, loc="left", fontsize=8, weight="bold")
fig.text(0.5, 0.015, "Dashed red line: full score. P: one-sided competitive P vs 2,000 gene-matched random sets (not applicable to loci). Filled markers: 95% CI excludes 1.", ha="center", fontsize=6, color="#444")
for e in ("png", "pdf"): fig.savefig(f"/path/to/project/outputs/figures/fig_immune_neutrophil_biology_partition.{e}", dpi=300)
