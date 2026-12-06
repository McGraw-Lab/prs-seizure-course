"""Figure for the reworked slide 17 of AES deck v34, in the style of slide 18 (123a)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, SF, ON, INK, NAVY = "#6a3d9a", "#2166ac", "#b2182b", "#222b38", "#14214b"
TC = {"-1.5": "#1a9850", "+0.0": "#fdae61", "+1.5": "#d73027", "bottom": "#1a9850", "middle": "#fdae61", "top": "#d73027"}; TL = {"-1.5": "PRS −1.5 SD", "+0.0": "PRS mean", "+1.5": "PRS +1.5 SD", "bottom": "Bottom third", "middle": "Middle third", "top": "Top third"}
pv = lambda p: "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}").lstrip("0"))
H = pd.read_csv(O + "immune_prs/124b_hr.csv"); C = pd.read_csv(O + "immune_prs/124b_curves.csv", dtype={"group": str}); ci = lambda r: f"{r.hr:.2f} ({r.lo:.2f}-{r.hi:.2f})"
h = lambda o, c, e="neut_ldpred2": H[(H.outcome == o) & (H.cell == c) & (H.exposure == e)].iloc[0]
fig = plt.figure(figsize=(12.3, 5.45))
def head(x, y, t, sub=None):
    fig.text(x, y, t, fontsize=11, weight="bold", va="top", color=INK)
    if sub: fig.text(x, y - 0.045, sub, fontsize=8.3, va="top", color="#444")
def at(d, g, t): x = d[d.group == g]; return float(x[x.t <= t].est.iloc[-1])
def curves(ax, out, kind, groups, xmax, band=True):
    d = C[(C.outcome == out) & (C.kind == kind)]
    for g in groups:
        x = d[d.group == g]
        if band: ax.fill_between(x.t, x.lo, x.hi, step="post", color=TC[g], alpha=0.13, lw=0)
        ax.step(x.t, x.est, where="post", color=TC[g], lw=2.2 if kind == "model" else 1.8, label=TL[g])
    ax.set_xlim(0, xmax); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=8.5, length=2.5); return d
# ------------------------------------------------------------ A relapse, model
head(0.005, 0.995, "A  Relapse: remaining seizure-free after a seizure", "Drug-resistant patients; adjusted curves, recurrent-event Cox model"); ax = fig.add_axes([0.045, 0.575, 0.255, 0.315]); d = curves(ax, "relapse", "model", ["-1.5", "+0.0", "+1.5"], 3)
ax.axvline(1, color="#888", ls=":", lw=0.9); ax.set_ylabel("P(still seizure-free)", fontsize=9); ax.set_xlabel("Years since last seizure", fontsize=9, labelpad=1); ax.legend(fontsize=7.8, frameon=False, loc="upper right", bbox_to_anchor=(1.0, 0.62), handlelength=1.6, labelspacing=0.25, borderaxespad=0.2)
r = h("relapse", "all patients"); ax.text(0.99, 1.0, f"At 1 y: {at(d, '-1.5', 1):.2f} / {at(d, '+0.0', 1):.2f} / {at(d, '+1.5', 1):.2f} (−1.5 / mean / +1.5 SD)\nRelapse hazard ratio per SD\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="right", va="top", fontsize=7.9, color=INK, linespacing=1.25, weight="bold")
# ------------------------------------------------------------ B 24-month seizure freedom, model
head(0.34, 0.995, "B  Attaining 24-month seizure freedom", "Drug-resistant patients; adjusted curves, Cox model from first note"); ax = fig.add_axes([0.38, 0.575, 0.255, 0.315]); d = curves(ax, "sf24", "model", ["-1.5", "+0.0", "+1.5"], 6)
ax.axvline(5, color="#888", ls=":", lw=0.9); ax.set_ylabel("P(attained)", fontsize=9); ax.set_xlabel("Years since first note", fontsize=9, labelpad=1); ax.legend(fontsize=7.8, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.62), handlelength=1.6, labelspacing=0.25, borderaxespad=0.2)
r = h("24-month seizure freedom", "all patients"); ax.text(0.01, 1.0, f"By 5 y: {at(d, '-1.5', 5):.2f} / {at(d, '+0.0', 5):.2f} / {at(d, '+1.5', 5):.2f} (−1.5 / mean / +1.5 SD)\nHazard ratio per SD (below 1 = slower)\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="left", va="top", fontsize=7.9, color=INK, linespacing=1.25, weight="bold" if r.p < .05 else "normal")
# ------------------------------------------------------------ C dose-response
head(0.675, 0.995, "C  Dose-response of the relapse hazard", "Drug-resistant patients; relative to the lowest fifth of PRS"); ax = fig.add_axes([0.715, 0.575, 0.27, 0.315]); q = pd.read_csv(O + "immune_prs/19v2_quintiles.csv"); sp = pd.read_csv(O + "immune_prs/51_spline_refQ1.csv")
ax.fill_between(sp.z, np.exp(sp.loghr - 1.96 * sp.se), np.exp(sp.loghr + 1.96 * sp.se), color=NAVY, alpha=0.12, lw=0); ax.plot(sp.z, np.exp(sp.loghr), color=NAVY, lw=2.2, label="Spline (95% CI)"); ax.axhline(1, color="#777", ls=":", lw=0.9)
ax.errorbar(q.z_mean[1:], q.hr[1:], yerr=[q.hr[1:] - q.lo[1:], q.hi[1:] - q.hr[1:]], fmt="o", color=ON, ms=6, capsize=2.5, lw=1.4, label="Fifth vs lowest fifth"); ax.plot(q.z_mean[0], 1, "o", mfc="white", mec=ON, ms=6)
for i in range(1, 5): ax.text(q.z_mean[i] + 0.08, q.hr[i] * (1.0 if i < 4 else 1.0), f"{q.hr[i]:.2f}" + ("*" if q.p[i] < .05 else ""), fontsize=7.8, color=INK, va="bottom", ha="left", weight="bold" if q.p[i] < .05 else "normal")
ax.set_yscale("log"); ax.set_yticks([0.7, 1, 1.5, 2, 3]); ax.set_yticklabels(["0.7", "1", "1.5", "2", "3"]); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.set_ylim(0.6, 3.4); ax.set_xlim(-2.5, 2.5); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("Neutrophil-count PRS, SD", fontsize=9, labelpad=1); ax.set_ylabel("Relapse hazard ratio", fontsize=9)
ax.legend(fontsize=7.8, frameon=False, loc="lower right", handlelength=1.6, labelspacing=0.25, borderaxespad=0.2); r5 = q.iloc[4]; ax.text(0.02, 1.0, f"Highest vs lowest fifth\n{r5.hr:.2f} ({r5.lo:.2f}-{r5.hi:.2f}), {pv(r5.p)}", transform=ax.transAxes, ha="left", va="top", fontsize=7.9, color=INK, weight="bold", linespacing=1.25)
# ------------------------------------------------------------ D, E observed Kaplan-Meier by third
head(0.005, 0.47, "D  Observed: seizure-free spells by third of PRS", "Drug-resistant patients; Kaplan-Meier, unadjusted"); ax = fig.add_axes([0.045, 0.085, 0.215, 0.27]); d = curves(ax, "relapse", "KM", ["bottom", "middle", "top"], 3, band=False); ax.axvline(1, color="#888", ls=":", lw=0.9)
ax.set_ylabel("P(still seizure-free)", fontsize=9); ax.set_xlabel("Years since last seizure", fontsize=9, labelpad=1); ax.legend(fontsize=7.6, frameon=False, loc="upper right", handlelength=1.4, labelspacing=0.25, borderaxespad=0.1)
ax.text(0.99, 0.5, f"At 1 y: {at(d, 'bottom', 1):.2f} / {at(d, 'middle', 1):.2f} / {at(d, 'top', 1):.2f}", transform=ax.transAxes, ha="right", va="top", fontsize=7.8, color=INK)
head(0.3, 0.47, "E  Observed: 24-month seizure freedom", "Drug-resistant patients; Kaplan-Meier, unadjusted"); ax = fig.add_axes([0.34, 0.085, 0.215, 0.27]); d = curves(ax, "sf24", "KM", ["bottom", "middle", "top"], 6, band=False); ax.axvline(5, color="#888", ls=":", lw=0.9)
ax.set_ylabel("P(attained)", fontsize=9); ax.set_xlabel("Years since first note", fontsize=9, labelpad=1); ax.text(0.02, 0.98, f"By 5 y: {at(d, 'bottom', 5):.2f} / {at(d, 'middle', 5):.2f} / {at(d, 'top', 5):.2f}\n(bottom / middle / top third)", transform=ax.transAxes, ha="left", va="top", fontsize=7.8, color=INK, linespacing=1.25)
# ------------------------------------------------------------ F forest
head(0.6, 0.47, "F  Hazard ratios per SD of PRS", "Cox models; drug resistance as covariate in all-patient models")
m2 = lambda hr, lo, hi: pd.Series(dict(hr=hr, lo=lo, hi=hi, p=(0.5 if lo < 1 < hi else 0.01)))
ROWS = [("Relapse hazard", None, None), ("All patients, LDpred2-auto", h("relapse", "all patients"), ON), ("Drug-resistant, LDpred2-auto", h("relapse", "drug-resistant"), ON), ("Drug-resistant, PRS-CS", m2(1.10, 0.97, 1.24), ON), ("Drug-resistant, lassosum", m2(1.11, 0.99, 1.23), ON),
        ("Attaining 24-month seizure freedom", None, None), ("All patients, LDpred2-auto", h("24-month seizure freedom", "all patients"), SF), ("Drug-resistant, LDpred2-auto", h("24-month seizure freedom", "drug-resistant"), SF), ("Drug-resistant, PRS-CS", h("24-month seizure freedom", "drug-resistant", "neut_prscs"), SF), ("Drug-resistant, lassosum", h("24-month seizure freedom", "drug-resistant", "neut_lassosum"), SF),
        ("All patients, height PRS (control)", h("24-month seizure freedom", "all patients", "height"), "#777777"),
        ("Attaining 12-month seizure freedom", None, None), ("All patients, LDpred2-auto", h("12-month seizure freedom", "all patients"), SF), ("Drug-resistant, LDpred2-auto", h("12-month seizure freedom", "drug-resistant"), SF)]
ax = fig.add_axes([0.80, 0.075, 0.075, 0.305]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9); n = len(ROWS)
for i, (lab, r, col) in enumerate(ROWS):
    hd = r is None; ax.text(-2.62 if hd else -2.5, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.9 if hd else 7.6, weight="bold" if hd else "normal", color=NAVY if hd else INK)
    if hd: continue
    s = r.p < .05; ax.plot([r.lo, r.hi], [i, i], color=col, lw=1.6); ax.plot(r.hr, i, "o", ms=5.5, color=col, mfc=col if s else "white", mew=1.3); ax.text(1.08, i, ci(r) + ("*" if s else ""), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.5, color=INK, weight="bold" if s else "normal")
ax.set_xlim(0.5, 1.7); ax.set_xticks([0.5, 1, 1.5]); ax.set_xticklabels(["0.5", "1", "1.5"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(n - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=7.8, length=2.5)
fig.text(0.6, 0.035, "HR (95% CI). Filled and *, P < .05 (Wald test, cluster-robust).", fontsize=7.4, color="#444", va="top")
fig.savefig(O + "figures/fig_124_cox_merged.png", dpi=250); print("wrote")
