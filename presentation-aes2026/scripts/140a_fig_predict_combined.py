"""Left-hand figure of the combined prediction slide of AES deck v48."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, CLN, INK = "#6a3d9a", "#5b6675", "#222b38"
PF = pd.read_csv(O + "immune_prs/136b_performance.csv"); RO = pd.read_csv(O + "immune_prs/136b_roc.csv"); ST = pd.read_csv(O + "immune_prs/139b_std_or.csv")
A_, B_, P_ = "A clinical", "B clinical + PRS", "P PRS alone"; COL = {A_: CLN, B_: PRS, P_: "#c4a6dc"}; LAB = {A_: "Clinical", B_: "Clinical + PRS", P_: "PRS alone"}
g = lambda m, k: PF[(PF.set == "all patients") & (PF.model == m) & (PF.measure == k)].iloc[0]
fig = plt.figure(figsize=(5.6, 5.4))
fig.text(0.01, 0.995, "A  Discrimination (out of fold)", fontsize=11.5, weight="bold", va="top", color=INK); ax = fig.add_axes([0.13, 0.585, 0.42, 0.345]); ax.plot([0, 1], [0, 1], color="#bbb", lw=0.8, ls=":")
for m in (P_, A_, B_): r = RO[RO.model == m].sort_values("threshold", ascending=False); ax.plot(1 - r.spec, r.sens, color=COL[m], lw=2.3 if m != P_ else 1.7, ls="-" if m != B_ else (0, (4, 1.5)))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=9, length=2.5); ax.set_xlabel("1 − specificity", fontsize=9.5, labelpad=1); ax.set_ylabel("Sensitivity", fontsize=9.5)
fig.text(0.6, 0.9, "C index (95% CI)", fontsize=9.5, weight="bold", color=INK, va="top")
for k, m in enumerate((A_, B_, P_)): r = g(m, "cindex"); fig.text(0.6, 0.845 - k * 0.075, f"{LAB[m]}\n{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})", fontsize=9, color=COL[m] if m != P_ else "#9a78bd", va="top", weight="bold", linespacing=1.15)
d = g("B minus A", "cindex"); fig.text(0.6, 0.615, f"Adding the PRS:\n{d.est:+.2f} ({d.lo:+.2f} to {d.hi:+.2f})", fontsize=9, color=INK, va="top", linespacing=1.15)
fig.text(0.01, 0.475, "B  What the model uses", fontsize=11.5, weight="bold", va="top", color=INK); fig.text(0.01, 0.425, "Odds ratio for relapse per SD of each predictor, sorted by size", fontsize=8.8, va="top", color="#444")
SC_ = {"language model": "#1b9e77", "chart review": "#d95f02", "hospital record": "#8a93a0", "genotype": PRS}
NM = {"dr": "Drug resistance", "nasm": "ASM count", "ltsl": "Time since last seizure (log)", "red": "ASM being reduced or stopped", "lnrel": "Earlier relapses (log)", "dur10": "Epilepsy duration", "dmiss": "Onset year unknown", "surg": "Prior surgery", "onset_young": "Onset before 18 y", "age10": "Age", "female": "Female", "prs": "Neutrophil-count PRS"}
ax = fig.add_axes([0.47, 0.06, 0.2, 0.32]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9)
for i, r in enumerate(ST.itertuples()): col = SC_[r.source]; ax.plot([1, r.or_sd], [i, i], color=col, lw=2.6); ax.plot(r.or_sd, i, "o", ms=6, color=col); ax.text(-0.06, i, NM[r.term], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.4, color=col, weight="bold" if i < 3 else "normal"); ax.text(1.06, i, f"{r.or_sd:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.4, color=INK)
ax.set_xlim(0.33, 2.0); ax.set_xticks([0.5, 1, 2]); ax.set_xticklabels(["0.5", "1", "2"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ST) - 0.5, -0.5); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=8.5, length=2.5)
fig.text(0.79, 0.37, "Source", fontsize=8.6, color=INK, va="top", weight="bold")
for k, (lab, col) in enumerate([("Notes (language\n   model)", "#1b9e77"), ("Chart review", "#d95f02"), ("Hospital record", "#8a93a0"), ("Genotype", PRS)]): fig.text(0.79, 0.32 - k * 0.055 - (0.03 if k else 0), "● " + lab, fontsize=8.2, color=col, va="top", linespacing=1.1)
fig.savefig(O + "figures/fig_140_predict_combined.png", dpi=250); print("wrote")
