"""123a (kept) reduced to panels A-C for the simplified deck v49."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, DR, SF, ON, INK, NAVY = "#6a3d9a", "#b35806", "#2166ac", "#b2182b", "#222b38", "#14214b"
TC = {-1.5: "#1a9850", 0.0: "#fdae61", 1.5: "#d73027"}; TL = {-1.5: "PRS −1.5 SD", 0.0: "PRS mean", 1.5: "PRS +1.5 SD"}
pv = lambda p: "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}").lstrip("0"))
E = pd.read_csv(O + "immune_prs/123b_effects.csv"); g = lambda term, q: E[(E.term == term) & E.quantity.str.startswith(q)].iloc[0]; ci = lambda r: f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})"
fig = plt.figure(figsize=(10.6, 3.9))
def head(x, y, t, sub=None):
    fig.text(x, y, t, fontsize=11, weight="bold", va="top", color=INK)
    if sub: fig.text(x, y - 0.065, sub, fontsize=8.3, va="top", color="#444")
# ------------------------------------------------------------ A, B curves
C = pd.read_csv(O + "immune_prs/123b_curves.csv"); C = C[C.dr == 1]
for j, (cv, ttl, sub, yl, q, qn_) in enumerate([("ongoing | seizure-free at visit", "A  Relapse: seizure-free now, ongoing later", "Drug-resistant patients; model-implied", "P(ongoing seizures)", "relapse rate ratio", "Relapse rate ratio per SD"),
                                               ("seizure-free | ongoing at visit", "B  Remission: ongoing now, seizure-free later", "Drug-resistant patients; model-implied", "P(seizure-free)", "remission rate ratio", "Remission rate ratio per SD")]):
    x0 = 0.045 + j * 0.335; head(x0 - 0.04, 0.995, ttl, sub); ax = fig.add_axes([x0, 0.15, 0.255, 0.66]); one = []
    for z_ in (1.5, 0.0, -1.5) if j == 0 else (-1.5, 0.0, 1.5):
        x = C[(C.curve == cv) & (C.z == z_)]; ax.fill_between(x.t, x.lo, x.hi, color=TC[z_], alpha=0.14, lw=0); ax.plot(x.t, x.est, color=TC[z_], lw=2.3, label=TL[z_])
    for z_ in (-1.5, 0.0, 1.5): x = C[(C.curve == cv) & (C.z == z_)]; one.append(float(x[np.isclose(x.t, 1)].est.iloc[0]))
    ax.axvline(1, color="#888", ls=":", lw=0.9); ax.set_xlim(0, 3); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_ylabel(yl, fontsize=9); ax.set_xlabel("Years after the visit", fontsize=9, labelpad=1)
    ax.legend(fontsize=7.8, frameon=False, loc="lower right", handlelength=1.6, labelspacing=0.25, borderaxespad=0.2) if j == 0 else ax.legend(fontsize=7.8, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.8), handlelength=1.6, labelspacing=0.25, borderaxespad=0.2)
    r = g("z", q); ax.text(0.99, 1.0, f"At 1 y: {one[0]:.2f} / {one[1]:.2f} / {one[2]:.2f} (−1.5 / mean / +1.5 SD)\n{qn_}\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="right", va="top", fontsize=7.9, color=INK, linespacing=1.25, weight="bold" if r.p < .05 else "normal")
# ------------------------------------------------------------ C long-run burden
LR = pd.read_csv(O + "immune_prs/123b_longrun.csv"); head(0.675, 0.995, "C  Long-run share of time with seizures", "Model-implied, against the PRS"); ax = fig.add_axes([0.715, 0.15, 0.27, 0.66])
x = LR[LR.dr == 1]; ax.fill_between(x.z, x.lo, x.hi, color=NAVY, alpha=0.12, lw=0); ax.plot(x.z, x.est, color=NAVY, lw=2.3); x0_ = LR[LR.dr == 0]; ax.fill_between(x0_.z, x0_.lo, x0_.hi, color="#777", alpha=0.08, lw=0); ax.plot(x0_.z, x0_.est, color="#777", lw=1.6, ls=(0, (4, 2)))
for z_ in (-1.5, 0.0, 1.5): e = float(x[np.isclose(x.z, z_)].est.iloc[0]); ax.plot(z_, e, "o", ms=8, color=TC[z_], mec="white", mew=0.8, zorder=5); ax.text(z_ - 0.08, e + 0.055, f"{e:.2f}", ha="right", fontsize=8.6, color=INK, weight="bold")
ax.text(2.45, float(x.est.iloc[-1]) + 0.07, "Drug-resistant", ha="right", fontsize=8.2, color=NAVY, weight="bold"); ax.text(2.45, float(x0_.est.iloc[-1]) - 0.2, "Not drug-resistant", ha="right", fontsize=8.2, color="#666")
ax.set_xlim(-2.5, 2.5); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("Neutrophil-count PRS, SD", fontsize=9, labelpad=1); ax.set_ylabel("Long-run probability", fontsize=9)
r = g("z", "long-run odds"); ax.text(0.02, 1.0, f"Long-run odds ratio per SD\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="left", va="top", fontsize=8.2, color=INK, weight="bold", linespacing=1.25)
fig.savefig(O + "figures/fig_141_markov_simple.png", dpi=250); print("wrote")
