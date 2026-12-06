"""Patient-scenario figure for the prediction model (138b)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; S = pd.read_csv(O + "immune_prs/138b_scenarios.csv"); OB = pd.read_csv(O + "immune_prs/138b_observed.csv"); INK, PRS, YG, OL, ON = "#222b38", "#6a3d9a", "#1b9e77", "#7570b3", "#b2182b"
TH = ["bottom", "middle", "top"]; fig = plt.figure(figsize=(12.3, 4.6))
def head(x, t, sub): fig.text(x, 0.99, t, fontsize=11.5, weight="bold", va="top", color=INK); fig.text(x, 0.925, sub, fontsize=8.8, va="top", color="#444")
def panel(ax, get, labels):
    for k, (key, col, lab) in enumerate(labels):
        v = [get(key, t) for t in TH]; x = np.arange(3) + (k - 0.5) * 0.3; e = np.array([a[0] for a in v]); lo = np.array([a[1] for a in v]); hi = np.array([a[2] for a in v])
        ax.errorbar(x, e, yerr=[e - lo, hi - e], fmt="o-", color=col, lw=2, ms=7, capsize=3, label=lab)
        for xi, ei in zip(x, e): ax.text(xi + (0.07 if k else -0.07), ei, f"{ei:.2f}", ha="left" if k else "right", va="center", fontsize=8.8, color=col, weight="bold")
    ax.set_xlim(-0.45, 2.45); ax.set_ylim(0, 1); ax.set_xticks(range(3)); ax.set_xticklabels(["Bottom third", "Middle third", "Top third"]); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=9.5, length=3); ax.set_xlabel("Neutrophil-count PRS", fontsize=10, labelpad=3)
for j, (tsl, ttl) in enumerate([(0.5, "Last seizure 6 months ago"), (2.0, "Last seizure 2 years ago")]):
    head(0.005 + j * 0.335, ("A  " if j == 0 else "B  ") + ttl, "Model prediction for the scenario patient (95% CI)"); ax = fig.add_axes([0.05 + j * 0.335, 0.2, 0.265, 0.6])
    g = lambda age, t: tuple(S[(S.tsl == tsl) & (S.age == age) & (S.third == t)][["p", "lo", "hi"]].iloc[0]); panel(ax, g, [(30, YG, "Age 30"), (60, OL, "Age 60")]); ax.set_ylabel("P(seizure-free for 1 year)", fontsize=10)
    ax.legend(fontsize=9.2, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.6, columnspacing=1.2, borderaxespad=0.1)
head(0.675, "C  Observed in drug-resistant patients", "Share of seizure-free visits followed by 1 seizure-free year (95% CI)"); ax = fig.add_axes([0.72, 0.2, 0.265, 0.6])
g = lambda ag, t: tuple(OB[(OB.age == ag) & (OB.third == t)][["prop", "lo", "hi"]].iloc[0]); panel(ax, g, [("younger", YG, "Younger than 55"), ("older", OL, "55 or older")]); ax.legend(fontsize=9.2, frameon=False, loc="lower left", bbox_to_anchor=(0.0, 1.0), ncol=2, handlelength=1.6, columnspacing=1.2, borderaxespad=0.1)
n = OB[OB.age == "all ages"]; ax.text(0.5, -0.3, f"{int(n.visits.sum())} visits, {int(n.patients.sum())} patients", transform=ax.transAxes, ha="center", fontsize=8.6, color="#666")
fig.savefig(O + "figures/fig_138_scenarios.png", dpi=250); print("wrote")
