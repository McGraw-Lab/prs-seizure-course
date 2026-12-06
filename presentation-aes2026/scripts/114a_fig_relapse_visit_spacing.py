"""Figures on the sensitivity of the relapse model to frequent seizures, visit spacing and inferred dates."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; NAVY, DR, MUTE, RED, TINT = "#14214B", "#B35806", "#5B6675", "#B5152B", "#E6E9EE"
A4 = pd.read_csv(O + "immune_prs/104b_results.csv"); A4 = A4[(A4.method == "LDpred2-auto") & A4.outcome.str.startswith("relapse")]; A4["key"] = A4.analysis.str.split(" ").str[0]
A11 = pd.read_csv(O + "immune_prs/111b_results.csv"); A11 = A11[A11.part == "A"]; A13 = pd.read_csv(O + "immune_prs/113b_results.csv"); A13 = A13[A13.person_time == "all remaining person-time"]; A13["key"] = A13.variant.str[:2]
def row(src, key):
    out = {}
    for st in ("drug-resistant", "all patients + DR"):
        if src == "104": r = A4[(A4.key == key) & (A4.set == st)].iloc[0]; out[st] = (r.est, r.lo, r.hi, int(r.patients), int(r.events))
        elif src == "111": r = A11[(A11.analysis == key) & (A11.population == st)].iloc[0]; out[st] = (r.est, r.lo, r.hi, int(r.patients), int(r.events))
        else: r = A13[(A13.key == key) & (A13.set == st)].iloc[0]; out[st] = (r.est, r.lo, r.hi, int(r.patients), int(r.relapses))
    return out
def forest(ax, rows, xn=1.95, fs=10, lab_x=-0.08, show_x=True):
    tr = ax.get_yaxis_transform(); y = 0
    for lab, d, bold in rows:
        y0 = y
        for st, c in (("drug-resistant", DR), ("all patients + DR", NAVY)):
            e, lo, hi, n, ev = d[st]; sig = lo > 1 or hi < 1
            ax.plot([lo, hi], [y, y], color=c, lw=1.6); ax.plot(e, y, "o", ms=6.5, mfc=c if sig else "white", mec=c, mew=1.5)
            ax.text(1.06, y, f"{e:.2f} ({lo:.2f}-{hi:.2f})" + ("*" if sig else ""), va="center", fontsize=fs - 0.5, color=c, fontweight="bold" if sig else "normal", transform=tr)
            ax.text(xn, y, f"{n} pts, {ev} relapses", va="center", fontsize=fs - 2, color=MUTE, transform=tr); y += 1
        ax.text(lab_x, y0 + 0.5, lab, ha="right", va="center", fontsize=fs, fontweight="bold" if bold else "normal", transform=tr, linespacing=0.95); y += 0.6
    ax.axvline(1, color=MUTE, lw=0.8, ls="--"); ax.set_xscale("log"); ax.set_xlim(0.6, 1.6); ax.set_xticks([0.6, 0.8, 1, 1.25, 1.5]); ax.set_xticklabels(["0.6", "0.8", "1", "1.25", "1.5"] if show_x else [], fontsize=fs - 1); ax.minorticks_off()
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(y - 0.3, -0.8)
def schematic(ax, fs=9):
    ax.axis("off"); ax.set_xlim(-8, 22); ax.set_ylim(-0.2, 3.5); V = [0, 6, 12, 18]
    for yb, lab in ((2.4, "What happened\n(weekly seizures)"), (0.7, "What the relapse\nmodel records")): ax.plot([0, 18], [yb, yb], color=MUTE, lw=1.2); ax.text(-0.6, yb, lab, ha="right", va="center", fontsize=fs, fontweight="bold", color=NAVY)
    ax.plot(np.arange(0, 18.01, 0.25), np.full(73, 2.4), "|", color=RED, ms=7, mew=1)
    for v in V:
        ax.plot([v, v], [0.35, 2.9], color=NAVY, lw=0.8, ls=":"); ax.text(v, 3.0, "visit", ha="center", va="bottom", fontsize=fs - 1, color=NAVY); ax.plot([v], [0.7], marker="X", ms=9, color=RED)
    for a in V[:-1]: ax.add_patch(plt.Rectangle((a + 0.3, 0.52), 5.4, 0.36, color=TINT, zorder=0)); ax.text(a + 3, 0.12, "apparent 6 months\nseizure-free", ha="center", va="center", fontsize=fs - 1.5, color=MUTE)
    ax.text(18.4, 0.7, "3 'relapses'", va="center", fontsize=fs - 1, color=RED); ax.text(18.4, 2.4, "about 78\nseizures", va="center", fontsize=fs - 1, color=RED)
LEG = lambda ax: (ax.plot([], [], "o", mfc=DR, mec=DR, label="Drug-resistant patients"), ax.plot([], [], "o", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)"), ax.plot([], [], "o", mfc="white", mec=MUTE, label="Open marker: 95% CI includes 1"))
PT = [("None removed (primary)", row("113", "V0"), True), ("Between 2 ongoing visits,\nmonthly or more at both", row("113", "Va"), False), ("… monthly or more at either", row("113", "Vb"), False), ("… last stated frequency\nmonthly or more", row("113", "Vc"), False), ("Between any 2 consecutive\nongoing visits", row("113", "Vd"), False)]
## (1) slide figure
fig = plt.figure(figsize=(12.3, 4.5)); TT = dict(fontsize=11.5, fontweight="bold", color=NAVY, ha="left", va="bottom")
fig.text(0.005, 0.93, "A  The problem: frequent seizures, visits months apart", **TT); schematic(fig.add_axes([0.0, 0.3, 0.47, 0.58]))
fig.text(0.02, 0.2, "Each visit records a seizure at or near the visit date (stated or inferred), so the clock\nof time since last seizure runs for months between visits. Fix: remove that person-time.", fontsize=9.5, va="top")
fig.text(0.5, 0.93, "B  Relapse hazard after removing that person-time", **TT); B = fig.add_axes([0.645, 0.2, 0.11, 0.69]); forest(B, PT, xn=2.17); B.set_xlabel("Hazard ratio per SD of PRS (95% CI)", fontsize=9.5); LEG(B)
fig.legend(*B.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9.5, ncol=3, columnspacing=1.2, handletextpad=0.3)
fig.savefig(O + "figures/fig_114_relapse_visit_spacing.png", dpi=200); plt.close(fig)
## (2) eFigure 12 (portrait)
PX = [("All patients (primary)", row("104", "S0"), True), ("Excluding patients ever\nwith daily seizures", row("104", "S1"), False), ("Excluding ever weekly or daily", row("104", "S2"), False), ("Excluding ever monthly\nor more frequent", row("104", "S3"), False)]
DT = [("Seizure dates with quoted\ntiming only", row("104", "S4"), False), ("Relapse ≥ 3 mo after\nlast seizure", row("111", "threshold: at least 3 mo seizure-free"), False), ("Relapse ≥ 6 mo after", row("111", "threshold: at least 6 mo seizure-free"), False), ("Relapse ≥ 12 mo after", row("111", "threshold: at least 12 mo seizure-free"), False)]
fig = plt.figure(figsize=(7.4, 9.6)); TT = dict(fontsize=10.5, fontweight="bold", color="black", ha="left", va="bottom"); FX = [0.42, 0, 0.19, 0]
fig.text(0.01, 0.972, "A  Frequent seizures and visits months apart in the relapse model", **TT); schematic(fig.add_axes([0.0, 0.845, 0.98, 0.12]), fs=8)
def panel(top, h, title, rows, last=False):
    fig.text(0.01, top + 0.004, title, **TT); ax = fig.add_axes([FX[0], top - h, FX[2], h - 0.012]); forest(ax, rows, xn=2.0, fs=8.5, show_x=last)
    if last: ax.set_xlabel("Hazard ratio for relapse per SD of PRS (95% CI)", fontsize=8.5)
    return ax
panel(0.81, 0.19, "B  Patients excluded by highest recorded seizure frequency", PX); panel(0.585, 0.235, "C  Person-time removed between consecutive visits", PT[1:] ); ax = panel(0.315, 0.2, "D  Seizure dates and time since the last seizure", DT, last=True); LEG(ax)
fig.legend(*ax.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=8.5, ncol=1, handletextpad=0.3)
E = "/path/to/project/manuscripts/neutrophil_prs_jama_neurology/supplement/figures/efig12_relapse_sensitivity"; fig.savefig(E + ".png", dpi=300); fig.savefig(E + ".pdf"); print("ok")
