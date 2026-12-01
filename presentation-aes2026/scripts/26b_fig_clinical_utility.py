"""Clinical-utility figure / slide (16:9) for the neutrophil-count PRS (26)."""
import re, shutil, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "pdf.fonttype": 42, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/immune_prs/"; F = "/path/to/project/outputs/figures/"; log = open(O + "26_log.txt").read(); U = pd.read_csv(O + "26_utility.csv")
def grab(pop, kind):
    blk = log.split(f"==== Model B, {pop}:")[1]; line = [l for l in blk.splitlines() if l.strip().startswith(f"out-of-fold {kind}")][0]; return [float(x) for x in re.findall(r"(\d\.\d{3})", line)]
fig = plt.figure(figsize=(13.333, 7.5)); fig.text(0.04, 0.94, "Clinical utility: does the neutrophil PRS add to a clinical model?", fontsize=22, weight="bold", va="top")
fig.text(0.04, 0.88, "Patient-level 10-fold cross-validation × 20 repeats (out-of-fold predictions); 95 % CIs from 1,000 patient bootstrap resamples", fontsize=12, color="#555", va="top")
names = ["compact clinical", "full clinical", "PRS only", "compact + PRS", "full + PRS"]; order = [1, 0, 2, 4, 3]; cols = ["#bdbdbd", "#969696", "#d73027", "#fc8d59", "#ef6548"]
for j, (pop, lab) in enumerate([("drug-resistant", "Drug-resistant\n106 patients, 440 relapses"), ("all patients", "All patients\n181 patients, 559 relapses")]):
    c = grab(pop, "C-index"); a = grab(pop, "AUC"); vals = {"C-index": [c[i] for i in order], "AUC, relapse ≤ 6 months": [a[i] for i in order]}
    ax = fig.add_axes([0.07 + j * 0.2, 0.16, 0.17, 0.56]); x = np.arange(2); w = 0.16
    for k in range(5): ax.bar(x + (k - 2) * w, [vals["C-index"][k], vals["AUC, relapse ≤ 6 months"][k]], w * 0.92, color=cols[k], label=names[k])
    for k in range(5):
        for xi, key in enumerate(vals): ax.text(xi + (k - 2) * w, vals[key][k] + 0.004, f"{vals[key][k]:.2f}", ha="center", fontsize=8.2, rotation=90, va="bottom")
    ax.axhline(0.5, color="#333", ls=":", lw=1); ax.set_ylim(0.4, 0.66); ax.set_xticks(x); ax.set_xticklabels(["C-index", "AUC, relapse\n≤ 6 months"]); ax.set_title(lab, fontsize=11, weight="bold", loc="left")
    if j == 0: ax.set_ylabel("out-of-fold discrimination (0.5 = chance)")
fig.legend(*fig.axes[0].get_legend_handles_labels(), loc="upper left", bbox_to_anchor=(0.06, 0.845), ncol=3, frameon=False, fontsize=10)
fig.text(0.07, 0.04, "A  Relapse timing (Model B): clinical predictors carry no out-of-fold\nsignal; the PRS lifts discrimination, but absolute values stay low.", fontsize=10.5, color="#333")
ax = fig.add_axes([0.67, 0.16, 0.2, 0.62])
rows = [("drug-resistant", "Model B relapse hazard", "C-index, compact clinical vs + PRS", "relapse C-index (DR)"), ("drug-resistant", "Model B relapse hazard", "AUC 6-month relapse, compact clinical vs + PRS", "6-month relapse AUC (DR)"),
        ("all patients", "Model B relapse hazard", "C-index, compact clinical vs + PRS", "relapse C-index (all)"), ("all patients", "Model B relapse hazard", "AUC 6-month relapse, compact clinical vs + PRS", "6-month relapse AUC (all)"),
        ("drug-resistant", "patient relapse rate", "Spearman predicted vs observed rate, compact clinical vs + PRS", "relapse-rate Spearman (DR)"), ("all patients", "patient relapse rate", "Spearman predicted vs observed rate, compact clinical vs + PRS", "relapse-rate Spearman (all)"),
        ("drug-resistant", "Model A burden", "weighted R2, compact clinical vs + PRS", "time-ongoing R² (DR)"), ("all patients", "Model A burden", "weighted R2, compact clinical vs + PRS", "time-ongoing R² (all)"),
        ("all patients", "Model A burden", "AUC ongoing > half of follow-up, compact clinical vs + PRS", "majority-ongoing AUC (all)")]
for i, (pop, oc, met, lab) in enumerate(rows):
    r = U[(U.population == pop) & (U.outcome == oc) & (U.metric == met)].iloc[0]; y = len(rows) - 1 - i; sig = r.lo > 0; col = "#d73027" if sig else "#fc8d59"
    ax.plot([r.lo, r.hi], [y, y], color=col, lw=2); ax.plot(r.delta, y, "s", color=col, ms=7, mfc=col if sig else "white"); ax.text(-0.02, y, lab, ha="right", va="center", fontsize=10, transform=ax.get_yaxis_transform())
    ax.text(1.03, y, f"{r.clinical:.2f} → {r.clinical_prs:.2f}", ha="left", va="center", fontsize=9.5, color="#444", transform=ax.get_yaxis_transform())
ax.axvline(0, color="#333", ls=":", lw=1); ax.set_xlim(-0.15, 0.3); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.7, len(rows) - 0.3); ax.set_xlabel("difference, compact clinical + PRS minus clinical")
ax.set_title("B  Gain from adding the PRS", fontsize=12, weight="bold", loc="left"); ax.text(1.03, len(rows) - 0.35, "clinical → + PRS", fontsize=9.5, color="#444", weight="bold", transform=ax.get_yaxis_transform())
fig.text(0.5, 0.04, "B  Filled: 95 % CI excludes 0. Gains are reliable for relapse timing,\nnot for the patient-level burden, where drug resistance already dominates.", fontsize=10.5, color="#333")
fig.savefig(F + "fig_immune_neutrophil_clinical_utility.png", dpi=300); fig.savefig(F + "fig_immune_neutrophil_clinical_utility.pdf"); shutil.copy(F + "fig_immune_neutrophil_clinical_utility.png", F + "slides/slide_clinical_utility.png"); print("written")
