"""Forest figure for the chromatin partition of the neutrophil-count PRS (35b_partition.csv)."""
import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
R = pd.read_csv("/path/to/project/outputs/immune_prs/35b_partition.csv").set_index("set")
ROWS = [("hdr", "Primary partitions"), ("Prog_only", "Progenitor only"), ("Neut_only", "Neutrophil lineage only"), ("Both_prog_and_neut", "Both"), ("Neither", "Neither (reference)"),
        ("hdr", "Within neutrophil lineage only"), ("Neut_only_precursor_stage", "Precursor stage"), ("Neut_only_late_only", "Late stage only"), ("hdr", "Controls"), ("Lymphoid_only", "Lymphoid only"), ("Erythroid_only", "Erythroid only")]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.4), gridspec_kw=dict(left=0.37, right=0.83, wspace=1.45, top=0.9, bottom=0.14)); RED = "#b2182b"
for ax, (e, lo, hi, p, ps, ttl, xlab) in zip(axs, [("hr_in", "hr_lo", "hr_hi", "p_in", "p_shift_B", "A  Relapse hazard", "HR per SD (95% CI)"), ("or_in", "or_lo", "or_hi", "p_occ_in", "p_shift_O", "B  Time with ongoing seizures", "OR per SD (95% CI)")]):
    ax.set_xscale("log"); ax.set_xlim(0.75, 1.75); ax.set_ylim(len(ROWS) - 0.5, -0.7); ax.axvline(1, color="#777", ls=":", lw=0.7); ax.set_xticks([0.8, 1, 1.25, 1.5]); ax.set_xticklabels(["0.8", "1", "1.25", "1.5"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for i, (k, lab) in enumerate(ROWS):
        if k == "hdr":
            if ax is axs[0]: ax.text(-2.4, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7, weight="bold")
            continue
        x = R.loc[k]; sig = x[p] < .05; ax.plot([x[lo], x[hi]], [i, i], color=RED if sig else "#f4a582", lw=1.1); ax.plot(x[e], i, "s", ms=3.8, color=RED if sig else "#f4a582", mfc=RED if sig else "white")
        ax.text(1.04, i, f"{x[e]:.2f} ({x[lo]:.2f}-{x[hi]:.2f}); {x[ps]:.2f}".replace("; 0.", "; ."), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.1)
        if ax is axs[0]: ax.text(-2.33, i, f"{lab} ({x.pct_snps:.0f}% of variants)" if x.pct_snps >= 1 else f"{lab} (<1%)", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.5)
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel(xlab); ax.set_title(ttl, loc="left", fontsize=8, weight="bold")
fig.text(0.5, 0.012, "In-set score alone. Filled markers: model P < .05. Value after the interval: one-sided competitive P from 1,000 shifted annotations (threshold .0167).", ha="center", fontsize=6.2, color="#444")
for ext in ("png", "pdf"): fig.savefig(f"/path/to/project/outputs/figures/fig_immune_neutrophil_chromatin_partition.{ext}", dpi=300)
