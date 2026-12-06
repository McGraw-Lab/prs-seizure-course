"""Figure for a back-up slide of the trial-emulation and simulation results."""
import pandas as pd, numpy as np, re, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "DejaVu Sans", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; NAVY, DR, MUTE = "#14214B", "#B35806", "#5B6675"
def get(f, an, col, val):
    d = pd.read_csv(O + f"immune_prs/{f}_results.csv"); d = d[(d.analysis.str.startswith(an)) & (d.baseline == "trial") & (d.method == "LDpred2-auto") & (d[col] == val)]
    return {p: d[d.population == p].iloc[0] for p in ("drug-resistant", "all patients + DR")}
ROWS = [("Ongoing seizures at entry", "Time to next seizure, 12 mo (HR)", get("107b", "primary", "outcome", "A next seizure within 12 mo (HR)")),
        ("Seizure-free at entry", "Time to first relapse, 24 mo (HR)", get("108b", "primary", "outcome", "A relapse (HR)")),
        ("Ongoing seizures at entry", "Number of seizures, 24 mo (RR)", get("109b", "ongoing-seizure index", "model", "negative binomial")),
        ("Seizure-free at entry", "Number of relapses, 24 mo (RR)", get("109b", "seizure-free index, 24-month window", "model", "negative binomial"))]
fig = plt.figure(figsize=(12.3, 4.3)); TT = dict(fontsize=11.5, fontweight="bold", color=NAVY, ha="left", va="bottom")
A = fig.add_axes([0.265, 0.2, 0.15, 0.66]); tr = A.get_yaxis_transform(); y = 0
fig.text(0.005, 0.93, "A  Does the PRS predict outcome after a trial-entry visit?", **TT)
for gi, (entry, out, r2) in enumerate(ROWS):
    if gi == 2: A.axhline(y - 0.45, color=MUTE, lw=0.6, xmin=-1.75, xmax=2.5, clip_on=False); A.text(-1.75, y + 0.12, "EVENT COUNT (exploratory)", fontsize=8.5, color=MUTE, fontweight="bold", transform=tr); y += 0.9
    y0 = y
    for st, c in (("drug-resistant", DR), ("all patients + DR", NAVY)):
        r = r2[st]; sig = r.lo > 1 or r.hi < 1
        A.plot([r.lo, r.hi], [y, y], color=c, lw=1.6); A.plot(r.est, y, "o", ms=7, mfc=c if sig else "white", mec=c, mew=1.5)
        A.text(1.06, y, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("*" if sig else ""), va="center", fontsize=10, color=c, fontweight="bold" if sig else "normal", transform=tr)
        A.text(1.88, y, f"{int(r.patients)} pts, {int(r.events)} ev", va="center", fontsize=8.5, color=MUTE, transform=tr); y += 1
    A.text(-0.08, y0 + 0.22, entry, ha="right", va="center", fontsize=10.5, fontweight="bold", transform=tr); A.text(-0.08, y0 + 0.82, out, ha="right", va="center", fontsize=9.5, color=MUTE, transform=tr); y += 0.6
A.text(-1.75, -0.95, "FIRST EVENT", fontsize=8.5, color=MUTE, fontweight="bold", transform=tr)
A.axvline(1, color=MUTE, lw=0.8, ls="--"); A.set_xscale("log"); A.set_xlim(0.6, 1.6); A.set_xticks([0.6, 0.8, 1, 1.25, 1.5]); A.set_xticklabels(["0.6", "0.8", "1", "1.25", "1.5"], fontsize=9.5); A.minorticks_off()
A.set_yticks([]); A.spines["left"].set_visible(False); A.set_ylim(y - 0.4, -1.3); A.set_xlabel("Ratio per SD of PRS (95% CI)", fontsize=10)
A.plot([], [], "o", mfc=DR, mec=DR, label="Drug-resistant patients"); A.plot([], [], "o", mfc=NAVY, mec=NAVY, label="All patients (drug resistance as covariate)"); A.plot([], [], "o", mfc="white", mec=MUTE, label="Open marker: 95% CI includes 1")
fig.legend(*A.get_legend_handles_labels(), loc="lower left", bbox_to_anchor=(0.0, 0.0), frameon=False, fontsize=9.5, ncol=3, columnspacing=1.2, handletextpad=0.3)
## panel B: simulated trials
D = []
for ln in open(O + "immune_prs/109b_log.txt"):
    m = re.match(r"\s+(\d) .*?\| power ([\d.]+) \| type I error ([\d.]+) .* randomised-n ratio vs design 1 ([\d.]+) \| screened per enrolled (\d+)", ln)
    if m: D.append((int(m.group(1)), float(m.group(2)), float(m.group(4)), int(m.group(5))))
NM = {1: "Standard trial", 2: "Adjust for PRS", 3: "Enrol top half of PRS", 4: "Enrol top fifth of PRS"}
B = fig.add_axes([0.81, 0.2, 0.155, 0.6]); fig.text(0.665, 0.93, "B  Simulated trials: patients randomised", **TT); fig.text(0.665, 0.845, "Relative to a standard trial. Relapse-count endpoint,\ntreatment rate ratio 0.7. Grey band: simulation error (± 5%)", fontsize=9, color=MUTE, ha="left", va="bottom")
B.axvspan(0.95, 1.05, color="#E6E9EE", zorder=0); B.axvline(1, color=MUTE, lw=0.8, ls="--")
for i, (k, pw, nr, scr) in enumerate(D):
    B.barh(i, nr, color=MUTE if k == 1 else NAVY, height=0.5, zorder=2); B.text(nr + 0.015, i, f"{nr:.2f}", va="center", fontsize=10.5, fontweight="bold", color=NAVY)
    B.text(-0.04, i - 0.12, NM[k], ha="right", va="center", fontsize=10.5, fontweight="bold" if k == 1 else "normal", transform=B.get_yaxis_transform())
    B.text(-0.04, i + 0.26, f"{scr} screened per enrolled" if scr > 1 else "all eligible patients", ha="right", va="center", fontsize=8.5, color=MUTE, transform=B.get_yaxis_transform())
B.set_xlim(0, 1.22); B.set_ylim(len(D) - 0.45, -0.5); B.set_yticks([]); B.spines["left"].set_visible(False); B.set_xticks([0, 0.25, 0.5, 0.75, 1]); B.set_xticklabels(["0", "0.25", "0.5", "0.75", "1"], fontsize=9.5); B.set_xlabel("Randomised n, same power (ratio)", fontsize=10)
fig.savefig(O + "figures/fig_110_trial_emulation.png", dpi=200); print("ok", D, [(r[1], {k: (round(v.est, 2), round(v.lo, 2), round(v.hi, 2)) for k, v in r[2].items()}) for r in ROWS])
