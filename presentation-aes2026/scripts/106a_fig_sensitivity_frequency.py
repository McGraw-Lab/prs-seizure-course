"""Forest figure of the sensitivity analyses to frequent seizures and inferred dates."""
import pandas as pd, numpy as np, re, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; R = pd.read_csv(O + "immune_prs/104b_results.csv"); R = R[R.method == "LDpred2-auto"]
NAVY, DR, MUTE = "#14214B", "#B35806", "#5B6675"
LAB = {"S0": "Primary analysis", "S1": "Excluding patients ever daily", "S2": "Excluding ever weekly or daily", "S3": "Excluding ever monthly or more", "S4": "Dates with quoted timing only",
       "S5a": "Only ≥ 6 mo after a seizure", "S5b": "Only ≥ 12 mo after a seizure", "S6": "≥ 6 mo, excluding weekly or daily"}
R["key"] = R.analysis.str.split(" ").str[0]
LABB = {"S0": "Primary analysis", "S1": "Excl. ever daily", "S2": "Excl. weekly or daily", "S3": "Excl. monthly or more"}
def forest(ax, d, xl, keys, lim, lab, xn, fs):
    y = 0; yt = []
    for k in keys:
        for st, c in (("drug-resistant", DR), ("all patients + DR", NAVY)):
            r = d[(d.key == k) & (d.set == st)].iloc[0]; sig = r.lo > 1 or r.hi < 1; tr = ax.get_yaxis_transform()
            ax.plot([r.lo, r.hi], [y, y], color=c, lw=1.6); ax.plot(r.est, y, "o", ms=7, mfc=c if sig else "white", mec=c, mew=1.5)
            ax.text(1.06, y, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("*" if sig else ""), va="center", fontsize=10, color=c, fontweight="bold" if sig else "normal", transform=tr)
            ax.text(xn, y, f"{int(r.patients)} pts" + (f", {int(r.events)} ev" if not np.isnan(r.events) else ""), va="center", fontsize=8.5, color=MUTE, transform=tr); yt.append((y, k)); y += 1
        y += 0.55
    ax.axvline(1, color=MUTE, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_xlim(*lim); tk = [0.6, 0.8, 1, 1.25, 1.5] if lim[1] < 1.6 else [0.5, 1, 2]; ax.set_xticks(tk); ax.set_xticklabels([str(v) for v in tk], fontsize=9.5); ax.minorticks_off()
    for k in keys: ax.text(-0.06, np.mean([a for a, kk in yt if kk == k]), lab[k], ha="right", va="center", fontsize=fs, fontweight="bold" if k == "S0" else "normal", transform=ax.get_yaxis_transform())
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(y - 0.3, -0.8); ax.set_xlabel(xl, fontsize=10)
fig = plt.figure(figsize=(12.3, 4.5)); TT = dict(fontsize=11.5, fontweight="bold", color=NAVY, ha="left", va="bottom")
A = fig.add_axes([0.215, 0.2, 0.14, 0.7]); forest(A, R[R.outcome.str.startswith("relapse")], "Hazard ratio per SD of PRS (95% CI)", ["S0", "S1", "S2", "S3", "S4", "S5a", "S5b", "S6"], (0.6, 1.5), LAB, 1.98, 10.5); fig.text(0.005, 0.925, "A  Relapse hazard (recurrent-event Cox)", **TT)
B = fig.add_axes([0.715, 0.56, 0.085, 0.34]); forest(B, R[R.outcome.str.startswith("time")], "Odds ratio per SD of PRS (95% CI)", ["S0", "S1", "S2", "S3"], (0.42, 2.0), LABB, 2.42, 10); fig.text(0.575, 0.925, "B  Time with ongoing seizures (2-state Markov)", **TT)
A.plot([], [], "o", mfc=DR, mec=DR, label="Drug-resistant patients"); A.plot([], [], "o", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)"); A.plot([], [], "o", mfc="white", mec=MUTE, label="Open marker: 95% CI includes 1")
fig.legend(*A.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9.5, ncol=3, columnspacing=1.2, handletextpad=0.3)
C = fig.add_axes([0.645, 0.17, 0.34, 0.15]); fig.text(0.575, 0.345, "C  Mean PRS by highest seizure frequency ever recorded", **TT); g = []
for ln in open(O + "immune_prs/104b_log.txt"):
    m = re.match(r"\s+(never monthly or more|monthly|weekly|daily)\s+patients (\d+), relapses (\d+), person-years (\d+), relapses per person-year ([\d.]+), mean PRS .* ([+-][\d.]+)", ln)
    if m: g.append((m.group(1), int(m.group(2)), float(m.group(5)), float(m.group(6))))
x = np.arange(len(g)); C.bar(x, [v[3] for v in g], color=[MUTE, "#C98A4B", "#B35806", "#7F3B08"], width=0.55); C.axhline(0, color="black", lw=0.8)
for i, v in enumerate(g): C.text(i, v[3] + (0.03 if v[3] >= 0 else -0.03), f"{v[3]:+.2f}", ha="center", va="bottom" if v[3] >= 0 else "top", fontsize=9.5)
NM = {"never monthly or more": "Never monthly", "monthly": "Monthly", "weekly": "Weekly", "daily": "Daily"}; C.set_xticks(x); C.set_xticklabels([NM[v[0]] + "\nn = %d\n%.2f relapses/y" % (v[1], v[2]) for v in g], fontsize=8.5); C.set_ylabel("Mean PRS, SD", fontsize=9.5); C.set_ylim(-0.42, 0.55); C.tick_params(axis="y", labelsize=9)
fig.savefig(O + "figures/fig_106_sensitivity_frequency.png", dpi=200); print("ok", g)
