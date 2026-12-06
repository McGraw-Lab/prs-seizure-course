"""Figure for a back-up slide on age at entry versus current age versus time since entry."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; NAVY, DR, MUTE, RED, TINT = "#14214B", "#B35806", "#5B6675", "#B5152B", "#E6E9EE"; SETS = (("drug-resistant", DR), ("all patients + DR", NAVY))
R = pd.read_csv(O + "immune_prs/119b_results.csv"); R = R[R.section == "1 relapse hazard"]
def g(model, term): return {st: tuple(R[(R.model.str.startswith(model)) & (R.term == term) & (R.set == st)].iloc[0][["est", "lo", "hi"]]) for st, _ in SETS}
def forest(ax, rows, xlim, ticks, xlabel, fs=9.5):
    tr = ax.get_yaxis_transform(); y = 0
    for lab, d in rows:
        y0 = y
        for st, c in SETS:
            e, lo, hi = d[st]; sig = lo > 1 or hi < 1
            ax.plot([lo, hi], [y, y], color=c, lw=1.6); ax.plot(e, y, "o", ms=6.5, mfc=c if sig else "white", mec=c, mew=1.5)
            ax.text(1.07, y, f"{e:.2f} ({lo:.2f}-{hi:.2f})" + ("*" if sig else ""), va="center", fontsize=fs - 0.5, color=c, fontweight="bold" if sig else "normal", transform=tr); y += 1
        ax.text(-0.1, y0 + 0.5, lab, ha="right", va="center", fontsize=fs, transform=tr, linespacing=0.95); y += 0.6
    ax.axvline(1, color=MUTE, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks], fontsize=fs - 1); ax.minorticks_off()
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(y - 0.3, -0.8); ax.set_xlabel(xlabel, fontsize=fs - 0.5)
fig = plt.figure(figsize=(12.3, 4.5)); TT = dict(fontsize=11, fontweight="bold", color=NAVY, ha="left", va="bottom")
## A: schematic, three invented patients on an age axis
fig.text(0.005, 0.93, "A  Current age = age at entry + time", **TT); ax = fig.add_axes([0.02, 0.3, 0.3, 0.55]); ax.set_xlim(20, 82); ax.set_ylim(-0.9, 3.6)
for y, a0, fu in ((2.6, 33, 3), (1.6, 51, 6), (0.6, 68, 2.5)):
    ax.plot([a0, a0 + fu], [y, y], color=RED, lw=5, solid_capstyle="butt"); ax.plot(a0, y, "o", color=NAVY, ms=8, zorder=3)
ax.text(33, 3.05, "entry", ha="center", fontsize=8.5, color=NAVY); ax.text(37.2, 2.6, "follow-up", va="center", fontsize=8.5, color=RED)
ax.annotate("", xy=(33, -0.25), xytext=(68, -0.25), arrowprops=dict(arrowstyle="<->", color=NAVY, lw=1.4)); ax.text(50.5, -0.38, "Between patients: decades of age at entry", ha="center", va="top", fontsize=9, color=NAVY, fontweight="bold")
ax.text(60.5, 1.6, "Within a patient:\na few years", va="center", fontsize=9, color=RED, fontweight="bold", linespacing=0.95)
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Age, years (invented patients)", fontsize=9); ax.tick_params(labelsize=9)
fig.text(0.005, 0.105, "Cohort: age at entry IQR 38 to 64 y; time since entry median 2.5 y (max 9.5).", fontsize=9, va="bottom")
## B, C
B = [("1  Age at entry (fixed)", g("1", "age at entry")), ("2  Current age\n(updated in time)", g("2", "current age")), ("3  Both terms:\nage at entry", g("3", "age at entry")), ("time since entry", g("3", "time since entry"))]
C = [("1  With age at entry", g("1", "PRS")), ("2  With current age", g("2", "PRS")), ("3  With both terms", g("3", "PRS"))]
fig.text(0.355, 0.93, "B  Relapse hazard, per 10 y", **TT); forest(fig.add_axes([0.475, 0.2, 0.1, 0.7]), B, (0.24, 1.25), [0.25, 0.5, 1], "Hazard ratio (95% CI)")
fig.text(0.665, 0.93, "C  Neutrophil-count PRS, per SD", **TT); forest(fig.add_axes([0.815, 0.36, 0.06, 0.54]), C, (0.9, 1.45), [1, 1.2, 1.4], "Hazard ratio (95% CI)")
h = [plt.Line2D([], [], marker="o", ls="", mfc=DR, mec=DR, label="Drug-resistant patients"), plt.Line2D([], [], marker="o", ls="", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)")]
fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9, ncol=2, columnspacing=1.2, handletextpad=0.3)
fig.savefig(O + "figures/fig_120_age_time_varying.png", dpi=200); print("ok")
