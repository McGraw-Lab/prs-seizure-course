"""Figure for the calibration and decision-curve analysis (script 60). Top row: observed and predicted risk by third of the neutrophil-count score."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, os, shutil
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/immune_prs/"; cal = pd.read_csv(O + "60_calibration.csv"); nb = pd.read_csv(O + "60_netbenefit.csv")
NAVY, PRS, GREY, INK = "#14214B", "#6A3D9A", "#9AA3AF", "#222B38"; cells = list(dict.fromkeys(cal.cell))
fig, ax = plt.subplots(2, 4, figsize=(13.2, 6.3), dpi=220)
for j, c in enumerate(cells):
    k = cal[cal.cell == c].set_index("metric"); a = ax[0, j]; x = np.arange(3); th = ["bottom", "middle", "top"]
    o = [k.est["obs_" + t] for t in th]; a.errorbar(x, o, yerr=[[k.est["obs_" + t] - k.lo["obs_" + t] for t in th], [k.hi["obs_" + t] - k.est["obs_" + t] for t in th]], fmt="o", color=INK, ms=7, capsize=3, lw=1.3, label="Observed (95% CI)", zorder=5)
    a.plot(x - 0.16, [k.est["expA_" + t] for t in th], "s", color=GREY, ms=7, label="Predicted, clinical model"); a.plot(x + 0.16, [k.est["expB_" + t] for t in th], "D", color=PRS, ms=6.5, label="Predicted, clinical + PRS")
    a.set_xticks(x); a.set_xticklabels(["Bottom", "Middle", "Top"]); a.set_xlim(-0.5, 2.5); a.set_ylim(0, 1); a.set_xlabel("Third of neutrophil-count PRS")
    rel = c.startswith("relapse"); a.set_ylabel("Risk of relapse within 1 y of a seizure" if rel else "Proportion of follow-up with ongoing seizures"); a.set_title(("Relapse within 1 y" if rel else "Time with ongoing seizures") + "\n" + ("drug-resistant patients" if "drug-resistant" in c else "all patients"), fontsize=10.5, fontweight="bold", color=NAVY)
    a.text(0.03, 0.985, "O/E top ÷ bottom, clinical model:\n%.2f (%.2f-%.2f); with PRS: %.2f (%.2f-%.2f)" % (k.est["oeA_top_over_bottom"], k.lo["oeA_top_over_bottom"], k.hi["oeA_top_over_bottom"], k.est["oeB_top_over_bottom"], k.lo["oeB_top_over_bottom"], k.hi["oeB_top_over_bottom"]), transform=a.transAxes, fontsize=8.3, color=INK, va="top")
    if j == 0: a.legend(frameon=False, fontsize=8.3, loc="lower left")
    d = nb[nb.cell == c]; b = ax[1, j]; b.axhline(0, color=GREY, lw=1, ls=":"); b.plot(d.threshold, d.treat_all, color=GREY, lw=1.3, ls="--", label="Act on all"); b.plot(d.threshold, d.clinical, color=INK, lw=1.6, label="Clinical model"); b.plot(d.threshold, d.with_score, color=PRS, lw=1.6, label="Clinical + PRS")
    sig = d[(d.diff_lo > 0) | (d.diff_hi < 0)]; b.plot(sig.threshold, sig.with_score, "*", color=PRS, ms=9)
    top = max(d.treat_all.max(), d.clinical.max(), d.with_score.max()); b.set_ylim(-0.08, top * 1.1 + 0.02); b.set_xlim(0.05, 0.95); b.set_xlabel("Risk threshold for action"); b.set_ylabel("Net benefit (" + ("relapse within 1 y" if rel else "ongoing seizures > half of follow-up") + ")", fontsize=8.6)
    if j == 0: b.legend(frameon=False, fontsize=8.3, loc="upper right")
fig.tight_layout(); F = "/path/to/project/outputs/figures/immune_prs_60_calibration_dca.png"; fig.savefig(F); shutil.copy(F, "/path/to/scratch/slides_v2/f_calib_dca.png"); print("ok")
