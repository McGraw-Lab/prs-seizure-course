"""140a (kept) with the odds-ratio panel replaced by per-visit SHAP values (top six predictors) and the share of attribution by data source (142b)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, CLN, INK = "#6a3d9a", "#5b6675", "#222b38"
PF = pd.read_csv(O + "immune_prs/136b_performance.csv"); RO = pd.read_csv(O + "immune_prs/136b_roc.csv"); ST = pd.read_csv(O + "immune_prs/139b_std_or.csv")
A_, B_, P_ = "A clinical", "B clinical + PRS", "P PRS alone"; COL = {A_: CLN, B_: PRS, P_: "#c4a6dc"}; LAB = {A_: "Clinical", B_: "Clinical + PRS", P_: "PRS alone"}
g = lambda m, k: PF[(PF.set == "all patients") & (PF.model == m) & (PF.measure == k)].iloc[0]
fig = plt.figure(figsize=(5.6, 5.4))
fig.text(0.01, 0.995, "A  Discrimination (out of fold)", fontsize=11.5, weight="bold", va="top", color=INK); ax = fig.add_axes([0.13, 0.62, 0.38, 0.31]); ax.plot([0, 1], [0, 1], color="#bbb", lw=0.8, ls=":")
for m in (P_, A_, B_): r = RO[RO.model == m].sort_values("threshold", ascending=False); ax.plot(1 - r.spec, r.sens, color=COL[m], lw=2.3 if m != P_ else 1.7, ls="-" if m != B_ else (0, (4, 1.5)))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=9, length=2.5); ax.set_xlabel("1 − specificity", fontsize=9.5, labelpad=1); ax.set_ylabel("Sensitivity", fontsize=9.5)
fig.text(0.58, 0.9, "C index (95% CI)", fontsize=9.5, weight="bold", color=INK, va="top")
for k, m in enumerate((A_, B_, P_)): r = g(m, "cindex"); fig.text(0.58, 0.845 - k * 0.07, f"{LAB[m]}\n{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})", fontsize=9, color=COL[m] if m != P_ else "#9a78bd", va="top", weight="bold", linespacing=1.15)
d = g("B minus A", "cindex"); fig.text(0.58, 0.63, f"Adding the PRS:\n{d.est:+.2f} ({d.lo:+.2f} to {d.hi:+.2f})", fontsize=9, color=INK, va="top", linespacing=1.15)
# ---- B per-visit SHAP values (142b) and share by data source
SH = pd.read_csv("/path/to/project/genetic_data/derived/immune_prs/bracket/shap_visits.csv"); SM = pd.read_csv(O + "immune_prs/142b_shap_summary.csv"); SO = pd.read_csv(O + "immune_prs/142b_shap_source.csv")
SC_ = {"language model": "#1b9e77", "chart review": "#d95f02", "hospital record": "#8a93a0", "genotype": PRS}
NM = {"dr": "Drug resistance", "nasm": "ASM count", "ltsl": "Time since last seizure", "red": "ASM being reduced", "lnrel": "Earlier relapses", "dur10": "Epilepsy duration", "dmiss": "Onset year unknown", "surg": "Prior surgery", "onset_young": "Onset before 18 y", "age10": "Age", "female": "Female", "prs": "Neutrophil-count PRS"}
fig.text(0.01, 0.5, "B  What moves each prediction (SHAP values)", fontsize=11.5, weight="bold", va="top", color=INK); fig.text(0.01, 0.452, "One dot per visit; right = towards staying seizure-free; red = high value of the predictor", fontsize=8.2, va="top", color="#444")
TOP = list(SM.term[:6]); ax = fig.add_axes([0.36, 0.17, 0.56, 0.245]); rng = np.random.default_rng(1); ax.axvline(0, color="#777", ls=":", lw=0.9)
for i, t in enumerate(TOP):
    d = SH[SH.term == t]; h, e = np.histogram(d.shap, bins=40); dens = h[np.clip(np.digitize(d.shap, e) - 1, 0, 39)] / max(h.max(), 1); y = i + rng.uniform(-1, 1, len(d)) * 0.36 * np.maximum(dens, 0.12)
    ax.scatter(d.shap, y, c=np.clip(d.value_z, -2, 2), cmap="coolwarm", vmin=-2, vmax=2, s=7, lw=0, alpha=0.85); src_ = SM[SM.term == t].source.iloc[0]
    ax.text(-0.02, i, NM[t], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.6, color=SC_[src_], weight="bold" if i < 3 else "normal"); ax.text(1.01, i, f"{100 * float(SM[SM.term == t].share.iloc[0]):.0f}%", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.2, color=INK)
ax.set_ylim(len(TOP) - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(-2.2, 2.2); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("Contribution to the prediction (log-odds)", fontsize=8.8, labelpad=1); ax.text(1.01, -0.75, "share", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.6, color="#666")
bx = fig.add_axes([0.03, 0.035, 0.94, 0.035]); bx.axis("off"); bx.set_xlim(0, 1); bx.set_ylim(0, 1); x0 = 0
LAB = {"language model": "Notes (language model)", "chart review": "Chart review", "hospital record": "Record", "genotype": "PRS"}
for r in SO.itertuples(): bx.barh(0.5, r.share, left=x0, height=1, color=SC_[r.source]); bx.text(x0 + r.share / 2, 0.5, f"{LAB[r.source]} {100 * r.share:.0f}%", ha="center", va="center", fontsize=7.8, color="white", weight="bold"); x0 += r.share
fig.text(0.03, 0.105, "Share of the model’s attribution by source of the information", fontsize=8.6, color=INK, weight="bold", va="top")
fig.savefig(O + "figures/fig_142_predict_shap.png", dpi=250); print("wrote")
