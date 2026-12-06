"""128a (kept) with the rate models under the censoring regimes (129b) added to the forest, for AES deck v38."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; SF, ON, INK, NAVY, GREY, IMP, PRS = "#2166ac", "#b2182b", "#222b38", "#14214b", "#9aa3ad", "#e08214", "#6a3d9a"
fig = plt.figure(figsize=(12.3, 5.45))
def head(x, y, t, sub=None, col=INK):
    fig.text(x, y, t, fontsize=11, weight="bold", va="top", color=col)
    if sub: fig.text(x, y - 0.045, sub, fontsize=8.3, va="top", color="#444")
# ------------------------------------------------------------ approach (invented patient)
V = [0.0, 1.0, 2.1, 3.0, 4.0]; FREQ = [None, None, "weekly", None, None]; LSD = [-0.35, None, 1.95, None, 3.55]   # visits (y), frequency reported, last-seizure date reported
rng = np.random.default_rng(5); diary = np.sort(rng.uniform(1.03, 1.93, 30))
def base(ax, title, sub):
    ax.set_xlim(-0.6, 4.25); ax.set_ylim(-1.15, 1.75); ax.axis("off"); ax.text(-0.6, 1.72, title, fontsize=10.2, weight="bold", color=NAVY, va="top"); ax.text(-0.6, 1.3, sub, fontsize=8.2, color="#444", va="top")
    ax.plot([-0.5, 4.15], [0, 0], color="#bbb", lw=1, zorder=0)
    for i, v in enumerate(V): ax.plot(v, -0.42, marker="^", ms=8, color=INK); ax.text(v, -0.72, f"Visit {i + 1}" + (f"\n“{FREQ[i]}”" if FREQ[i] else ""), ha="center", va="top", fontsize=7.6, color=ON if FREQ[i] else INK, weight="bold" if FREQ[i] else "normal", linespacing=1.1)
def spell(ax, a, b, col=SF, alpha=0.9, hatch=None): ax.barh(0, b - a, left=a, height=0.36, color=col, alpha=alpha, hatch=hatch, edgecolor="white" if hatch else "none", lw=0)
def seiz(ax, xs, col=ON, h=0.42, lw=2.2): [ax.plot([x, x], [-h / 2, h / 2 + 0.1], color=col, lw=lw, solid_capstyle="butt") for x in xs]
head(0.005, 0.995, "Approach: one invented patient (illustration, not real data)", "Seizures are dated only by the “last seizure” reported at each visit; seizures in between go undocumented")
ax = fig.add_axes([0.02, 0.63, 0.46, 0.27]); base(ax, "What the notes give", "Blue: time counted as seizure-free. Red: dated seizures. Hatched: probably a false remission")
spell(ax, 0.0, 1.0); spell(ax, 1.0, 1.95, hatch="////", alpha=0.45); spell(ax, 1.95, 3.55); spell(ax, 3.55, 4.0); seiz(ax, [1.95, 3.55]); ax.text(1.47, 0.42, "?", ha="center", fontsize=13, weight="bold", color=ON)
ax.annotate("“last seizure 3 weeks ago”", (1.95, 0.33), (2.3, 0.62), fontsize=7.6, color=ON, arrowprops=dict(arrowstyle="-", color=ON, lw=0.7))
ax = fig.add_axes([0.02, 0.335, 0.46, 0.27]); base(ax, "A  Time-varying censoring", "Intervals next to a visit reporting weekly or daily seizures leave the risk set: no person-time, no relapses")
spell(ax, 0.0, 1.0); spell(ax, 1.0, 3.0, col=GREY, alpha=0.35); spell(ax, 3.0, 3.55); spell(ax, 3.55, 4.0); seiz(ax, [3.55]); seiz(ax, [1.95], col=GREY); ax.text(2.0, 0.42, "removed", ha="center", fontsize=8.4, color="#555", style="italic")
ax = fig.add_axes([0.02, 0.04, 0.46, 0.27]); base(ax, "B  Multiple imputation of a seizure diary", "Seizures simulated at the reported frequency up to the reported last seizure; 50 diaries; PRS not used")
spell(ax, 0.0, 1.0); spell(ax, 1.95, 3.55); spell(ax, 3.55, 4.0); seiz(ax, diary, col=IMP, h=0.3, lw=1.1); seiz(ax, [1.95, 3.55]); ax.text(1.47, 0.42, "simulated", ha="center", fontsize=8.4, color=IMP, weight="bold")
# ------------------------------------------------------------ results forest
R = pd.concat([pd.read_csv(O + "immune_prs/127b_results.csv"), pd.read_csv(O + "immune_prs/129b_results.csv")]); R = R[R.method == "LDpred2-auto"]; g = lambda a, m, s: R[(R.analysis.str.startswith(a)) & (R.model == m) & (R.set == s)].iloc[0]
head(0.52, 0.995, "Results: neutrophil-count PRS, ratio per SD (95% CI)", "Filled, P < .05 (Wald test, cluster-robust; imputation pooled by Rubin’s rules)")
ROWS = [("Time to next dated seizure (relapse hazard)", None, None, None), ("Reported dates (primary)", "0 primary", "gap", INK), ("A  Weekly-or-more intervals removed", "A1", "gap", GREY), ("A  Monthly-or-more intervals removed", "A3", "gap", GREY), ("B  Reported + imputed seizures", "B1 gap-time relapse model, rates x 1.0", "gap", IMP),
        ("Seizure rate", None, None, None), ("Reported dates, rate model", "0 reported dates, ag", "ag", INK), ("A  Weekly-or-more intervals removed", "A1 weekly or more at either end, ag", "ag", GREY), ("A  Monthly-or-more intervals removed", "A3 monthly or more at either end, ag", "ag", GREY), ("B  Imputed diary, rate model", "B2 Andersen-Gill rate model, rates x 1.0", "ag", IMP), ("B  Imputed diary, count model", "B2 negative-binomial count model, rates x 1.0", "nb", IMP)]
for j, (st, ttl) in enumerate([("all patients + DR", "All patients"), ("drug-resistant", "Drug-resistant")]):
    ax = fig.add_axes([0.72 + j * 0.14, 0.2, 0.055, 0.65]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9); ax.axvline(float(g("0 primary", "gap", st).est), color=INK, ls="-", lw=0.6, alpha=0.25)
    for i, (lab, a, m, col) in enumerate(ROWS):
        if j == 0: ax.text(-3.9 if a is None else -3.75, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9 if a is None else 8.6, weight="bold" if a is None else "normal", color=NAVY if a is None else INK)
        if a is None: continue
        r = g(a, m, st); sg = r.p < .05; ax.plot([r.lo, r.hi], [i, i], color=col if col != GREY else "#5b6675", lw=1.8); ax.plot(r.est, i, "o", ms=7, color=col if col != GREY else "#5b6675", mfc=(col if col != GREY else "#5b6675") if sg else "white", mew=1.5)
        ax.text(1.12, i, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.6, color=INK, weight="bold" if sg else "normal")
    ax.set_xlim(0.85, 2.3); ax.set_xticks([1, 1.5, 2]); ax.set_xticklabels(["1", "1.5", "2"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ROWS) - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=8.2, length=2.5)
    ax.set_title(ttl, fontsize=9, weight="bold", loc="left", pad=3, color=INK)
fig.text(0.52, 0.145, "A, censoring: seizures in low-frequency periods only; conservative.", fontsize=7.9, color="#5b6675", va="top", weight="bold")
fig.text(0.52, 0.112, "    Person-time removed (weekly or more): 9% below the median PRS, 21% above it.", fontsize=7.7, color="#5b6675", va="top")
fig.text(0.52, 0.079, "B, simulated diary: all seizures, removed periods filled in; depends on the assumed rates.", fontsize=7.9, color=IMP, va="top", weight="bold")
fig.text(0.52, 0.042, "Together they bracket the association with seizure rate: about 1.25 to 1.7 per SD.", fontsize=8.6, color=INK, va="top", weight="bold")
fig.savefig(O + "figures/fig_130_undocumented_seizures_v2.png", dpi=250); print("wrote")
