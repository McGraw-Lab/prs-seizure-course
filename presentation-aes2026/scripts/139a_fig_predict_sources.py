"""136a (kept) with panel E redrawn."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, CLN, INK, NAVY, ON = "#6a3d9a", "#5b6675", "#222b38", "#14214b", "#b2182b"
PF = pd.read_csv(O + "immune_prs/136b_performance.csv"); RO = pd.read_csv(O + "immune_prs/136b_roc.csv"); CA = pd.read_csv(O + "immune_prs/136b_calibration.csv"); BP = pd.read_csv(O + "immune_prs/136b_by_prs.csv"); CO = pd.read_csv(O + "immune_prs/136b_coefficients.csv")
A_, B_, P_ = "A clinical", "B clinical + PRS", "P PRS alone"; COL = {A_: CLN, B_: PRS, P_: "#c4a6dc"}; LAB = {A_: "Clinical", B_: "Clinical + PRS", P_: "PRS alone"}
g = lambda m, k, s="all patients": PF[(PF.set == s) & (PF.model == m) & (PF.measure == k)].iloc[0]; f3 = lambda r, d=2: f"{r.est:.{d}f} ({r.lo:.{d}f} to {r.hi:.{d}f})"
fig = plt.figure(figsize=(12.3, 5.45))
def head(x, y, t, sub=None):
    fig.text(x, y, t, fontsize=11, weight="bold", va="top", color=INK)
    if sub: fig.text(x, y - 0.045, sub, fontsize=8.3, va="top", color="#444")
n_v = int(g(A_, "cindex").visits); n_p = int(g(A_, "cindex").patients)
# ------------------------------------------------------------ A ROC
head(0.005, 0.995, "A  Discrimination", f"Out-of-fold predictions; {n_v} seizure-free visits, {n_p} patients"); ax = fig.add_axes([0.045, 0.56, 0.2, 0.33]); ax.plot([0, 1], [0, 1], color="#bbb", lw=0.8, ls=":")
for m in (P_, A_, B_): r = RO[RO.model == m].sort_values("threshold", ascending=False); ax.plot(1 - r.spec, r.sens, color=COL[m], lw=2.2 if m != P_ else 1.6, ls="-" if m != B_ else (0, (4, 1.5)), label=f"{LAB[m]}: {g(m, 'cindex').est:.2f}")
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("1 − specificity", fontsize=9, labelpad=1); ax.set_ylabel("Sensitivity", fontsize=9); ax.legend(title="C index", title_fontsize=8, fontsize=8, frameon=False, loc="lower right", handlelength=1.8, labelspacing=0.25)
# ------------------------------------------------------------ B calibration
head(0.285, 0.995, "B  Calibration", "Remaining seizure-free for 1 year, by fifth of predicted probability"); ax = fig.add_axes([0.325, 0.56, 0.2, 0.33]); ax.plot([0, 1], [0, 1], color="#bbb", lw=0.8, ls=":")
for m in (A_, B_): c = CA[CA.model == m]; ax.plot(c.predicted, c.observed, "o-", color=COL[m], lw=1.8, ms=5.5, mfc=COL[m] if m == B_ else "white", mew=1.4, label=LAB[m])
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("Predicted", fontsize=9, labelpad=1); ax.set_ylabel("Observed", fontsize=9); ax.legend(fontsize=8, frameon=False, loc="upper left", handlelength=1.8, labelspacing=0.25)
r = g(B_, "o_e"); ax.text(0.98, 0.05, f"Observed ÷ expected\n{f3(r)}", transform=ax.transAxes, ha="right", va="bottom", fontsize=7.9, color=INK, linespacing=1.25)
# ------------------------------------------------------------ C by fifth of the PRS
head(0.565, 0.995, "C  Probability of relapse within 1 year, by fifth of neutrophil-count PRS", "Observed (95% CI) against the two models’ out-of-fold predictions"); ax = fig.add_axes([0.61, 0.56, 0.375, 0.33]); b = BP[(BP.groups == 5) & (BP.group > 0)].sort_values("group"); x = np.arange(1, 6)
ax.plot(x, b.pred_A, "s-", color=CLN, lw=1.8, ms=6, mfc="white", mew=1.4, label="Predicted, clinical model"); ax.plot(x, b.pred_B, "D-", color=PRS, lw=1.8, ms=5.5, label="Predicted, clinical + PRS")
ax.errorbar(x, b.observed, yerr=[b.observed - b.obs_lo, b.obs_hi - b.observed], fmt="o", color=ON, ms=7, capsize=3, lw=1.4, label="Observed", zorder=5)
for xi, r in zip(x, b.itertuples()): ax.text(xi, -0.2, f"{int(r.visits)} visits\n{int(r.patients)} patients", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=7.2, color="#666", linespacing=1.15)
ax.set_xlim(0.6, 5.4); ax.set_ylim(0, 1.0); ax.set_yticks([0, 0.2, 0.4, 0.6, 0.8]); ax.set_xticks(x); ax.set_xticklabels(["Lowest", "2", "3", "4", "Highest"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_ylabel("P(relapse within 1 y)", fontsize=9); ax.legend(fontsize=8, frameon=False, loc="upper left", ncol=3, handlelength=1.6, columnspacing=1.0, borderaxespad=0.1)
s = BP[(BP.groups == 5) & (BP.group == 0)].iloc[0]; fig.text(0.61, 0.425, f"Observed ÷ expected, highest ÷ lowest fifth (1 = equally calibrated across the PRS):\nclinical {s.oe_A:.2f} ({s.oe_A_lo:.2f} to {s.oe_A_hi:.2f});  clinical + PRS {s.oe_B:.2f} ({s.oe_B_lo:.2f} to {s.oe_B_hi:.2f})", fontsize=8, color=INK, va="top", linespacing=1.3)
# ------------------------------------------------------------ D performance table
head(0.005, 0.36, "D  Performance, out of fold (95% CI)", "10-fold cross-validation by patient, 20 repeats; patient bootstrap"); ax = fig.add_axes([0.005, 0.02, 0.6, 0.27]); ax.axis("off"); ax.set_xlim(0, 1); ax.set_ylim(0, 1)
ROWS = [("C index", "cindex", 2), ("Brier score (lower is better)", "brier", 3), ("Scaled Brier score", "scaled_brier", 2), ("Calibration slope (ideal 1)", "cal_slope", 2), ("Observed ÷ expected (ideal 1)", "o_e", 2)]; XS = [0.0, 0.3, 0.535, 0.775]; HD = ["", "Clinical", "Clinical + PRS", "Difference"]
for xh, h in zip(XS, HD): ax.text(xh, 0.95, h, fontsize=8.8, weight="bold", color=NAVY, va="center")
ax.plot([0, 1], [0.87, 0.87], color="#c5ccd6", lw=0.8)
for i, (lab, k, d) in enumerate(ROWS):
    y = 0.76 - i * 0.165; ax.text(XS[0], y, lab, fontsize=8.6, color=INK, va="center")
    for xh, m in zip(XS[1:], (A_, B_, "B minus A")): r = g(m, k); sg = (m == "B minus A") and ((r.lo > 0) or (r.hi < 0)); ax.text(xh, y, f3(r, d), fontsize=8.6, color=PRS if m == B_ else INK, va="center", weight="bold" if sg else "normal")
# ------------------------------------------------------------ E coefficients
head(0.625, 0.375, "E  What the model uses", "Odds ratio for relapse per SD of each predictor, sorted by size")
ST = pd.read_csv(O + "immune_prs/139b_std_or.csv"); SC_ = {"language model": "#1b9e77", "chart review": "#d95f02", "hospital record": "#8a93a0", "genotype": PRS}
NM = {"dr": "Drug resistance", "nasm": "ASM count", "ltsl": "Time since last seizure (log)", "red": "ASM being reduced or stopped", "lnrel": "Earlier relapses (log)", "dur10": "Epilepsy duration", "dmiss": "Onset year unknown", "surg": "Prior surgery", "onset_young": "Onset before 18 y", "age10": "Age", "female": "Female", "prs": "Neutrophil-count PRS"}
ax = fig.add_axes([0.775, 0.045, 0.09, 0.25]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9)
for i, r in enumerate(ST.itertuples()): col = SC_[r.source]; ax.plot([1, r.or_sd], [i, i], color=col, lw=2.4); ax.plot(r.or_sd, i, "o", ms=5.5, color=col); ax.text(-0.06, i, NM[r.term], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.9, color=col, weight="bold" if i < 3 else "normal"); ax.text(1.06, i, f"{r.or_sd:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.9, color=INK)
ax.set_xlim(0.33, 2.0); ax.set_xticks([0.5, 1, 2]); ax.set_xticklabels(["0.5", "1", "2"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ST) - 0.5, -0.5); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=7.2, length=2.5)
fig.text(0.905, 0.3, "Source", fontsize=7, color=INK, va="top", weight="bold")
for k, (lab, col) in enumerate([("From notes\n   (language model)", "#1b9e77"), ("Chart review", "#d95f02"), ("Hospital record", "#8a93a0"), ("Genotype", PRS)]): fig.text(0.905, 0.255 - k * 0.05 - (0.02 if k else 0), "● " + lab, fontsize=6.8, color=col, va="top", linespacing=1.1)
fig.savefig(O + "figures/fig_139_predict_seizure_free_sources.png", dpi=250); print("wrote")
