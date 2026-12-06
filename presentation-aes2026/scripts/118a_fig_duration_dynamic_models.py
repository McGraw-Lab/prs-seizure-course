"""Figure for a back-up slide on duration of epilepsy / uncontrolled seizures in the dynamic models."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; NAVY, DR, MUTE, RED, TINT = "#14214B", "#B35806", "#5B6675", "#B5152B", "#E6E9EE"; SETS = (("drug-resistant", DR), ("all patients + DR", NAVY))
R6 = pd.read_csv(O + "immune_prs/116b_results.csv"); R7 = pd.read_csv(O + "immune_prs/117b_results.csv"); R7 = R7[R7.method == "LDpred2-auto"]
def g6(section, model, term): return {st: tuple(R6[(R6.section == section) & (R6.model == model) & (R6.term == term) & (R6.set == st)].iloc[0][["est", "lo", "hi"]]) for st, _ in SETS}
def g7(outcome, model, term): return {st: tuple(R7[(R7.outcome == outcome) & (R7.model == model) & (R7.term == term) & (R7.set == st)].iloc[0][["est", "lo", "hi"]]) for st, _ in SETS}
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
D1 = "D1 epilepsy duration at entry"
B = [("Relapse hazard (HR)", g6("1 relapse hazard", D1, "D1")), ("Relapse rate,\nMarkov model (HR)", g6("2 Markov", D1, "D1 relapse rate")), ("Remission rate,\nMarkov model (HR)", g6("2 Markov", D1, "D1 remission rate")), ("Time with ongoing\nseizures (OR)", g6("3 time ongoing", D1, "D1"))]
C = [("Age at entry, per 10 y:\nrelapse hazard (HR)", g7("relapse hazard", "+ age at entry", "age per 10 y")), ("Age at entry, per 10 y:\ntime ongoing (OR)", g7("time ongoing", "+ age at entry", "age per 10 y")), ("Ongoing run, per year:\nremission (HR)", g6("4 remission by interval", "D3 observed ongoing-run length", "per year"))]
P = [("Relapse (HR): primary", g7("relapse hazard", "primary covariates", "PRS per SD")), ("+ age at entry", g7("relapse hazard", "+ age at entry", "PRS per SD")), ("Time ongoing (OR):\nprimary", g7("time ongoing", "primary covariates", "PRS per SD")), ("+ age at entry", g7("time ongoing", "+ age at entry", "PRS per SD"))]
fig = plt.figure(figsize=(12.3, 4.5)); TT = dict(fontsize=11, fontweight="bold", color=NAVY, ha="left", va="bottom")
## A: invented timeline
fig.text(0.005, 0.93, "A  What was measured (invented patient)", **TT); ax = fig.add_axes([0.005, 0.12, 0.3, 0.8]); ax.axis("off"); ax.set_xlim(-1, 31); ax.set_ylim(-3.4, 4.2)
ax.plot([0, 30], [0, 0], color=MUTE, lw=1.3); ax.add_patch(plt.Rectangle((20, -0.28), 10, 0.56, color=TINT, zorder=0)); ax.text(25, 0.5, "follow-up (notes)", ha="center", fontsize=8.5, color=MUTE)
for x, lab, ha in ((0, "first\nseizure", "left"), (17.4, "last seizure\nbefore entry", "right"), (19.7, "first\nvisit", "left")): ax.plot([round(x), round(x)], [-0.35, 0.35], color=NAVY, lw=1.6); ax.text(x - (0.5 if x == 0 else 0), -0.55, lab, ha=ha, va="top", fontsize=8.5, color=NAVY, linespacing=0.95)
ax.plot([2, 5, 9, 12, 15, 17, 22, 23.5, 25, 26.5], np.zeros(10), "|", color=RED, ms=9, mew=1.3)
def br(x0, x1, y, lab, c, below=False):
    ax.annotate("", xy=(x0, y), xytext=(x1, y), arrowprops=dict(arrowstyle="<->", color=c, lw=1.4)); ax.text((x0 + x1) / 2, y + (-0.22 if below else 0.18), lab, ha="center", va="top" if below else "bottom", fontsize=9, color=c, fontweight="bold")
br(0, 20, 2.6, "Epilepsy duration at entry", NAVY); br(0, 17, 1.35, "Active span at entry", DR); br(22, 26.5, -2.0, "Ongoing run\n(observed)", RED, below=True)
ax.text(-1, 3.75, "Age at entry = age at onset + epilepsy duration", fontsize=8.5, color=MUTE, va="center")
ax.text(-1, -3.15, "Not used: chart-review duration bins, which were\nassigned with the outcome label and describe it.", fontsize=8.5, color="black", va="center", linespacing=1.0)
## B, C, D
fig.text(0.325, 0.93, "B  Epilepsy duration at entry, per 10 y", **TT); forest(fig.add_axes([0.45, 0.16, 0.09, 0.74]), B, (0.7, 1.45), [0.8, 1, 1.25], "HR or OR (95% CI)")
fig.text(0.675, 0.93, "C  What does show an association", **TT); forest(fig.add_axes([0.81, 0.6, 0.08, 0.31]), C, (0.42, 1.3), [0.5, 0.75, 1], "HR or OR (95% CI)", fs=8.8)
fig.text(0.675, 0.435, "D  Neutrophil-count PRS, per SD", **TT); axd = fig.add_axes([0.81, 0.11, 0.08, 0.31]); forest(axd, P, (0.85, 2.2), [1, 1.5, 2], "HR or OR (95% CI)", fs=8.8)
h = [plt.Line2D([], [], marker="o", ls="", mfc=DR, mec=DR, label="Drug-resistant patients"), plt.Line2D([], [], marker="o", ls="", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)"), plt.Line2D([], [], marker="o", ls="", mfc="white", mec=MUTE, label="Open marker: 95% CI includes 1")]
fig.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9, ncol=3, columnspacing=1.2, handletextpad=0.3)
fig.savefig(O + "figures/fig_118_duration_dynamic_models.png", dpi=200); print("ok")
