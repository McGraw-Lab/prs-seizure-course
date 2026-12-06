"""Wide version of the prediction figure for AES deck v51."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, CLN, INK = "#6a3d9a", "#5b6675", "#222b38"
PF = pd.read_csv(O + "immune_prs/136b_performance.csv"); RO = pd.read_csv(O + "immune_prs/136b_roc.csv"); SM = pd.read_csv(O + "immune_prs/142b_shap_summary.csv"); SO = pd.read_csv(O + "immune_prs/142b_shap_source.csv")
SH = pd.read_csv("/path/to/project/genetic_data/derived/immune_prs/bracket/shap_visits.csv")
A_, B_, P_ = "A clinical", "B clinical + PRS", "P PRS alone"; COL = {A_: CLN, B_: PRS, P_: "#c4a6dc"}; LAB = {A_: "Clinical", B_: "Clinical + PRS", P_: "PRS alone"}
g = lambda m, k: PF[(PF.set == "all patients") & (PF.model == m) & (PF.measure == k)].iloc[0]
fig = plt.figure(figsize=(12.3, 4.55))
fig.text(0.005, 0.99, "A  Discrimination (out of fold)", fontsize=11.5, weight="bold", va="top", color=INK); ax = fig.add_axes([0.045, 0.14, 0.2, 0.7]); ax.plot([0, 1], [0, 1], color="#bbb", lw=0.8, ls=":")
for m in (P_, A_, B_): r = RO[RO.model == m].sort_values("threshold", ascending=False); ax.plot(1 - r.spec, r.sens, color=COL[m], lw=2.3 if m != P_ else 1.7, ls="-" if m != B_ else (0, (4, 1.5)))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=9, length=2.5); ax.set_xlabel("1 − specificity", fontsize=9.5, labelpad=1); ax.set_ylabel("Sensitivity", fontsize=9.5)
fig.text(0.262, 0.84, "C index (95% CI)", fontsize=9.5, weight="bold", color=INK, va="top")
for k, m in enumerate((A_, B_, P_)): r = g(m, "cindex"); fig.text(0.262, 0.75 - k * 0.125, f"{LAB[m]}\n{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})", fontsize=9, color=COL[m] if m != P_ else "#9a78bd", va="top", weight="bold", linespacing=1.15)
d = g("B minus A", "cindex"); fig.text(0.262, 0.36, f"Adding the PRS:\n{d.est:+.2f} ({d.lo:+.2f} to {d.hi:+.2f})", fontsize=9, color=INK, va="top", linespacing=1.15)
SC_ = {"language model": "#1b9e77", "chart review": "#d95f02", "hospital record": "#8a93a0", "genotype": PRS}
NM = {"dr": "Drug resistance", "nasm": "ASM count", "ltsl": "Time since last seizure", "red": "ASM being reduced", "lnrel": "Earlier relapses", "dur10": "Epilepsy duration", "dmiss": "Onset year unknown", "surg": "Prior surgery", "onset_young": "Onset before 18 y", "age10": "Age", "female": "Female", "prs": "Neutrophil-count PRS"}
fig.text(0.415, 0.99, "B  What moves each prediction (SHAP values)", fontsize=11.5, weight="bold", va="top", color=INK); fig.text(0.415, 0.925, "One dot per visit. Right = toward staying seizure-free. Red = high value of the predictor, blue = low.", fontsize=8.8, va="top", color="#444")
TOP = list(SM.term[:8]); ax = fig.add_axes([0.585, 0.25, 0.365, 0.6]); rng = np.random.default_rng(1); ax.axvline(0, color="#777", ls=":", lw=0.9)
for i, t in enumerate(TOP):
    dd = SH[SH.term == t]; h, e = np.histogram(dd.shap, bins=40); dens = h[np.clip(np.digitize(dd.shap, e) - 1, 0, 39)] / max(h.max(), 1); y = i + rng.uniform(-1, 1, len(dd)) * 0.36 * np.maximum(dens, 0.12)
    ax.scatter(dd.shap, y, c=np.clip(dd.value_z, -2, 2), cmap="coolwarm", vmin=-2, vmax=2, s=11, lw=0, alpha=0.85); src_ = SM[SM.term == t].source.iloc[0]
    ax.text(-0.02, i, NM[t], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=9.6, color=SC_[src_], weight="bold" if i < 3 else "normal"); ax.text(1.01, i, f"{100 * float(SM[SM.term == t].share.iloc[0]):.0f}%", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.2, color=INK)
ax.set_ylim(len(TOP) - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(-2.2, 2.2); ax.tick_params(labelsize=9, length=2.5); ax.set_xlabel("Contribution to the prediction (log-odds)", fontsize=9.2, labelpad=1); ax.text(1.01, -0.85, "share", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.2, color="#666")
fig.text(0.415, 0.115, "C  Where the model’s information comes from", fontsize=10.5, color=INK, weight="bold", va="top")
bx = fig.add_axes([0.415, 0.0, 0.575, 0.055]); bx.axis("off"); bx.set_xlim(0, 1); bx.set_ylim(0, 1); x0 = 0; LB = {"language model": "Notes, read by the language model", "chart review": "Chart review", "hospital record": "Record", "genotype": "PRS"}
for r in SO.itertuples(): bx.barh(0.5, r.share, left=x0, height=1, color=SC_[r.source]); bx.text(x0 + r.share / 2, 0.5, f"{LB[r.source]} {100 * r.share:.0f}%", ha="center", va="center", fontsize=8.8, color="white", weight="bold"); x0 += r.share
fig.savefig(O + "figures/fig_143_predict_shap_wide.png", dpi=250); print("wrote")
