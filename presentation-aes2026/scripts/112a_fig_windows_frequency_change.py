"""Figure for a back-up slide on relapse hazard by time since the last seizure and change in seizure frequency."""
import pandas as pd, numpy as np, re, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; NAVY, DR, MUTE, RED, TINT = "#14214B", "#B35806", "#5B6675", "#B5152B", "#E6E9EE"; R = pd.read_csv(O + "immune_prs/111b_results.csv")
fig = plt.figure(figsize=(12.3, 4.5)); TT = dict(fontsize=11.5, fontweight="bold", color=NAVY, ha="left", va="bottom")
def forest(ax, rows, lim, ticks, xn, evlab):
    tr = ax.get_yaxis_transform(); y = 0
    for lab, an, bold in rows:
        y0 = y
        for st, c in (("drug-resistant", DR), ("all patients + DR", NAVY)):
            r = R[(R.analysis == an) & (R.population == st)].iloc[0]; sig = r.lo > 1 or r.hi < 1
            ax.plot([r.lo, r.hi], [y, y], color=c, lw=1.6); ax.plot(r.est, y, "o", ms=7, mfc=c if sig else "white", mec=c, mew=1.5)
            ax.text(1.06, y, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("*" if sig else ""), va="center", fontsize=10, color=c, fontweight="bold" if sig else "normal", transform=tr)
            ax.text(xn, y, evlab(r), va="center", fontsize=8.5, color=MUTE, transform=tr); y += 1
        ax.text(-0.08, y0 + 0.5, lab, ha="right", va="center", fontsize=10.5, fontweight="bold" if bold else "normal", transform=tr); y += 0.55
    ax.axvline(1, color=MUTE, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_xlim(*lim); ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks], fontsize=9.5); ax.minorticks_off(); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(y - 0.3, -0.8)
## panel A
fig.text(0.005, 0.93, "A  Relapse, by how long the patient had been seizure-free", **TT)
sa = fig.add_axes([0.02, 0.69, 0.46, 0.2]); sa.axis("off"); sa.set_xlim(-3, 19); sa.set_ylim(-1.9, 1.5)
sa.plot([0, 18], [0, 0], color=MUTE, lw=1.5); sa.add_patch(plt.Rectangle((0, -0.22), 6, 0.44, color=TINT, zorder=0)); sa.plot([0], [0], marker="X", ms=11, color=RED); sa.plot([9.5], [0], marker="X", ms=11, color=RED)
for m in (1, 3, 6, 12): sa.plot([m, m], [-0.3, 0.3], color=NAVY, lw=1.2); sa.text(m, -0.5, f"{m} mo", ha="center", va="top", fontsize=8.5, color=NAVY)
sa.text(-0.55, 0, "last\nseizure", ha="right", va="center", fontsize=9, color=RED); sa.text(9.5, 0.5, "relapse: counted", ha="center", va="bottom", fontsize=9, color=RED); sa.text(3, 0.5, "not yet 'in remission'", ha="center", va="bottom", fontsize=8.5, color=MUTE)
sa.text(18.2, 0, "time", va="center", fontsize=8.5, color=MUTE); sa.text(-2.9, -1.9, "Move the line that defines remission: 1, 3, 6 or 12 months without a seizure", fontsize=9.5, color="black", va="bottom")
A = fig.add_axes([0.2, 0.2, 0.13, 0.45])
forest(A, [("Any time (primary)", "all person-time (primary)", True), ("After ≥ 1 mo seizure-free", "threshold: at least 1 mo seizure-free", False), ("After ≥ 3 mo", "threshold: at least 3 mo seizure-free", False), ("After ≥ 6 mo", "threshold: at least 6 mo seizure-free", False), ("After ≥ 12 mo", "threshold: at least 12 mo seizure-free", False)],
       (0.8, 1.5), [0.8, 1, 1.25, 1.5], 2.12, lambda r: f"{int(r.events)} relapses"); A.set_xlabel("Relapse hazard ratio per SD of PRS (95% CI)", fontsize=9.5)
## panel B
fig.text(0.535, 0.93, "B  Change in seizure frequency after a visit with seizures", **TT)
sb = fig.add_axes([0.535, 0.69, 0.46, 0.2]); sb.axis("off"); sb.set_xlim(0, 10); sb.set_ylim(0, 3)
m = re.search(r"improved (\d+), unchanged (\d+), worse (\d+)", open(O + "immune_prs/111b_log.txt").read()); imp, unc, wor = map(int, m.groups())
bx = dict(boxstyle="round,pad=0.35", fc="white", ec=NAVY, lw=1.2)
sb.text(1.5, 1.9, "Baseline visit\nseizures ongoing,\nfrequency recorded", ha="center", va="center", fontsize=9, bbox=bx); sb.annotate("", xy=(4.55, 1.9), xytext=(2.85, 1.9), arrowprops=dict(arrowstyle="-|>", color=NAVY, lw=1.5)); sb.text(3.7, 2.25, "3-15 mo", ha="center", fontsize=8.5, color=MUTE)
sb.text(5.6, 1.9, "Next visit\nwith a frequency", ha="center", va="center", fontsize=9, bbox=bx)
sb.text(6.95, 1.9, f"lower: {imp}\nsame: {unc}\nhigher: {wor}", ha="left", va="center", fontsize=9, color=NAVY); sb.text(8.3, 1.9, "(90 patients,\ncategory level)", ha="left", va="center", fontsize=8.5, color=MUTE)
sb.text(0.05, 0.02, "Does the PRS predict who improves (a trial's responder endpoint)?", fontsize=9.5, va="bottom")
B = fig.add_axes([0.725, 0.2, 0.1, 0.45])
forest(B, [("Lower frequency category", "B2 improved (lower level at follow-up), first pair", False), ("≥ 50% fall in numeric rate", "B3 50% responder, first pair", False), ("≥ 50% fall, all visit pairs", "B3 50% responder, all pairs, cluster-robust", False)],
       (0.5, 4), [0.5, 1, 2, 4], 2.3, lambda r: f"{int(r.patients)} pts"); B.set_xlabel("Odds ratio for improvement per SD of PRS (95% CI)\n> 1: more improvement at higher PRS", fontsize=9.5)
A.plot([], [], "o", mfc=DR, mec=DR, label="Drug-resistant patients"); A.plot([], [], "o", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)"); A.plot([], [], "o", mfc="white", mec=MUTE, label="Open marker: 95% CI includes 1")
fig.legend(*A.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9.5, ncol=3, columnspacing=1.2, handletextpad=0.3)
fig.savefig(O + "figures/fig_112_windows_frequency_change.png", dpi=200); print("ok", imp, unc, wor)
