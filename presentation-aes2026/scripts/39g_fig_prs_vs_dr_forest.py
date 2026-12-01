"""Simple forest version of the PRS vs drug-resistance contrast."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; P = pd.read_csv(O + "immune_prs/39c_prs_by_process.csv"); P = P[(P.outcome_model == "Model A") & (P.model == "DR main effect")]
PRS, DR = "#6a3d9a", "#b35806"; SPECS = [("paper", "Primary covariates", True), ("clinical set + PC1-2", "Clinical covariates", False)]
ROWS = [("PRS, all patients", "Neutrophil-count PRS, per SD", PRS), ("Drug resistance", "Drug resistance", DR)]
COLS = [("relapse rate ratio", "Relapse rate"), ("remission rate ratio", "Remission rate"), ("long-run odds ratio", "Burden of ongoing seizures")]
fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.9), sharey=True); fig.subplots_adjust(left=0.215, right=0.985, top=0.8, bottom=0.25, wspace=0.1); print(f"{'':52s}" + "".join(f"{c[0]:>30s}" for c in COLS))
ypos = {}; y = 0
for term, lab, col in ROWS:
    for key, slab, filled in SPECS: ypos[(term, key)] = y; y += 1
    y += 0.6
for j, (q, ttl) in enumerate(COLS):
    ax = axs[j]; ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.8)
    for term, lab, col in ROWS:
        for key, slab, filled in SPECS:
            r = P[(P.term == term) & (P.quantity == q) & P.spec.str.startswith(key)].iloc[0]; e, l, h = np.exp(r.beta), np.exp(r.beta - 1.96 * r.se), np.exp(r.beta + 1.96 * r.se); yy = ypos[(term, key)]
            ax.plot([l, h], [yy, yy], color=col, lw=1.4); ax.plot(e, yy, "o" if filled else "s", ms=5, color=col, mfc=col if filled else "white", mew=1.2)
            ax.text(h * 1.08, yy, f"{e:.2f} ({l:.2f}-{h:.2f})", va="center", ha="left", fontsize=6.2, color="#222")
            if j == 0: ax.text(-0.04, yy, slab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.6, color="#333")
    ax.set_xlim(0.12, 130); ax.set_xticks([0.25, 1, 4]); ax.set_xticklabels(["0.25", "1", "4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(y - 0.9, -1.1); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_title(ttl, fontsize=8, weight="bold", loc="left", pad=13)
    ax.set_xlabel(["Rate ratio (95% CI)", "Rate ratio (95% CI)", "Odds ratio (95% CI)"][j], fontsize=6.8); ax.text(0, 1.0, ["seizure-free → ongoing seizures", "ongoing seizures → seizure-free", "long-run odds of ongoing seizures"][j], transform=ax.transAxes, fontsize=5.9, color="#555", va="bottom")
for term, lab, col in ROWS: axs[0].text(-0.62, ypos[(term, "paper")] - 0.75, lab, transform=axs[0].get_yaxis_transform(), ha="left", va="center", fontsize=7.4, weight="bold", color=col)
fig.text(0.5, 0.02, "One visit-state model in all patients containing both factors. Primary covariates: ancestry principal components 1-2 and epilepsy surgery (207 patients).\nClinical covariates: these plus sex, age at onset, MRI category and EEG abnormality (189 patients). The models were not prespecified.", ha="center", fontsize=5.9, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_prs_vs_dr_forest.{ext}", dpi=300)
for term, lab, col in ROWS:
    for key, slab, filled in SPECS:
        s = ""
        for q, _ in COLS: r = P[(P.term == term) & (P.quantity == q) & P.spec.str.startswith(key)].iloc[0]; s += f"{np.exp(r.beta):12.2f} ({np.exp(r.beta - 1.96 * r.se):.2f}-{np.exp(r.beta + 1.96 * r.se):.2f}) p {r.p:.4f}"
        print(f"{lab + ' | ' + slab:52s}{s}")
