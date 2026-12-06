"""Figure for the reworked slide 18 of AES deck v33."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; PRS, DR, SF, ON, INK, NAVY = "#6a3d9a", "#b35806", "#2166ac", "#b2182b", "#222b38", "#14214b"
TC = {-1.5: "#1a9850", 0.0: "#fdae61", 1.5: "#d73027"}; TL = {-1.5: "PRS −1.5 SD", 0.0: "PRS mean", 1.5: "PRS +1.5 SD"}
pv = lambda p: "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}").lstrip("0"))
E = pd.read_csv(O + "immune_prs/123b_effects.csv"); g = lambda term, q: E[(E.term == term) & E.quantity.str.startswith(q)].iloc[0]; ci = lambda r: f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})"
fig = plt.figure(figsize=(12.3, 5.45))
def head(x, y, t, sub=None):
    fig.text(x, y, t, fontsize=11, weight="bold", va="top", color=INK)
    if sub: fig.text(x, y - 0.045, sub, fontsize=8.3, va="top", color="#444")
# ------------------------------------------------------------ A, B curves
C = pd.read_csv(O + "immune_prs/123b_curves.csv"); C = C[C.dr == 1]
for j, (cv, ttl, sub, yl, q, qn_) in enumerate([("ongoing | seizure-free at visit", "A  Relapse: seizure-free now, ongoing later", "Drug-resistant patients; model-implied", "P(ongoing seizures)", "relapse rate ratio", "Relapse rate ratio per SD"),
                                               ("seizure-free | ongoing at visit", "B  Remission: ongoing now, seizure-free later", "Drug-resistant patients; model-implied", "P(seizure-free)", "remission rate ratio", "Remission rate ratio per SD")]):
    x0 = 0.045 + j * 0.335; head(x0 - 0.04, 0.995, ttl, sub); ax = fig.add_axes([x0, 0.575, 0.255, 0.315]); one = []
    for z_ in (1.5, 0.0, -1.5) if j == 0 else (-1.5, 0.0, 1.5):
        x = C[(C.curve == cv) & (C.z == z_)]; ax.fill_between(x.t, x.lo, x.hi, color=TC[z_], alpha=0.14, lw=0); ax.plot(x.t, x.est, color=TC[z_], lw=2.3, label=TL[z_])
    for z_ in (-1.5, 0.0, 1.5): x = C[(C.curve == cv) & (C.z == z_)]; one.append(float(x[np.isclose(x.t, 1)].est.iloc[0]))
    ax.axvline(1, color="#888", ls=":", lw=0.9); ax.set_xlim(0, 3); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_ylabel(yl, fontsize=9); ax.set_xlabel("Years after the visit", fontsize=9, labelpad=1)
    ax.legend(fontsize=7.8, frameon=False, loc="lower right", handlelength=1.6, labelspacing=0.25, borderaxespad=0.2) if j == 0 else ax.legend(fontsize=7.8, frameon=False, loc="upper left", bbox_to_anchor=(0.0, 0.8), handlelength=1.6, labelspacing=0.25, borderaxespad=0.2)
    r = g("z", q); ax.text(0.99, 1.0, f"At 1 y: {one[0]:.2f} / {one[1]:.2f} / {one[2]:.2f} (−1.5 / mean / +1.5 SD)\n{qn_}\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="right", va="top", fontsize=7.9, color=INK, linespacing=1.25, weight="bold" if r.p < .05 else "normal")
# ------------------------------------------------------------ C long-run burden
LR = pd.read_csv(O + "immune_prs/123b_longrun.csv"); head(0.675, 0.995, "C  Long-run share of time with ongoing seizures", "Model-implied, against the PRS"); ax = fig.add_axes([0.715, 0.575, 0.27, 0.315])
x = LR[LR.dr == 1]; ax.fill_between(x.z, x.lo, x.hi, color=NAVY, alpha=0.12, lw=0); ax.plot(x.z, x.est, color=NAVY, lw=2.3); x0_ = LR[LR.dr == 0]; ax.fill_between(x0_.z, x0_.lo, x0_.hi, color="#777", alpha=0.08, lw=0); ax.plot(x0_.z, x0_.est, color="#777", lw=1.6, ls=(0, (4, 2)))
for z_ in (-1.5, 0.0, 1.5): e = float(x[np.isclose(x.z, z_)].est.iloc[0]); ax.plot(z_, e, "o", ms=8, color=TC[z_], mec="white", mew=0.8, zorder=5); ax.text(z_ - 0.08, e + 0.055, f"{e:.2f}", ha="right", fontsize=8.6, color=INK, weight="bold")
ax.text(2.45, float(x.est.iloc[-1]) + 0.07, "Drug-resistant", ha="right", fontsize=8.2, color=NAVY, weight="bold"); ax.text(2.45, float(x0_.est.iloc[-1]) - 0.2, "Not drug-resistant", ha="right", fontsize=8.2, color="#666")
ax.set_xlim(-2.5, 2.5); ax.set_ylim(0, 1); ax.set_yticks([0, 0.25, 0.5, 0.75, 1]); ax.set_yticklabels(["0", "", "0.5", "", "1"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_xlabel("Neutrophil-count PRS, SD", fontsize=9, labelpad=1); ax.set_ylabel("Long-run probability", fontsize=9)
r = g("z", "long-run odds"); ax.text(0.02, 1.0, f"Long-run odds ratio per SD\n{ci(r)}, {pv(r.p)}", transform=ax.transAxes, ha="left", va="top", fontsize=8.2, color=INK, weight="bold", linespacing=1.25)
# ------------------------------------------------------------ D observed changes between visits
OB = pd.read_csv(O + "immune_prs/123b_observed.csv"); head(0.005, 0.47, "D  Observed changes of state between visits", "Drug-resistant patients, by third of PRS; not a model"); ax = fig.add_axes([0.045, 0.085, 0.2, 0.27]); TH = ["bottom", "middle", "top"]; TC3 = dict(zip(TH, [TC[-1.5], TC[0.0], TC[1.5]])); w = 0.38
def wil(k_, n): p = k_ / n; z = 1.96; c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n); return p, c - h, c + h
for j, (fr, off) in enumerate([("seizure-free", -w / 2), ("ongoing seizures", w / 2)]):
    for i, th in enumerate(TH):
        r = OB[(OB["from"] == fr) & (OB.third == th)].iloc[0]; p, lo, hi = wil(r.changed, r.intervals); ax.bar(i + off, p, w * 0.92, color=TC3[th], alpha=0.9 if j == 0 else 0.35, edgecolor=TC3[th], lw=1.0, hatch=None if j == 0 else "////"); ax.plot([i + off, i + off], [lo, hi], color="#333", lw=0.9); ax.text(i + off, hi + 0.012, f"{int(r.changed)}/{int(r.intervals)}", ha="center", fontsize=7, color=INK)
ax.set_xticks(range(3)); ax.set_xticklabels(["Bottom\nthird", "Middle\nthird", "Top\nthird"]); ax.set_ylim(0, 0.52); ax.set_yticks([0, 0.2, 0.4]); ax.tick_params(labelsize=8.3, length=2.5); ax.set_ylabel("Share of intervals", fontsize=9)
ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, fc="#888", ec="#888", label="Relapse (seizure-free → ongoing)"), plt.Rectangle((0, 0), 1, 1, fc="#88888859", ec="#888", hatch="////", label="Remission (ongoing → seizure-free)")], fontsize=7.6, frameon=False, loc="upper left", bbox_to_anchor=(1.02, 1.02), handlelength=1.4, labelspacing=0.4, borderaxespad=0)
a = OB[OB["from"] == "seizure-free"].iloc[0]; b = OB[OB["from"] == "ongoing seizures"].iloc[0]
fig.text(0.257, 0.25, "Trend per SD of PRS (exploratory;\nlogistic, clustered by patient):", fontsize=7.8, color="#444", va="top", linespacing=1.25)
fig.text(0.257, 0.175, f"relapse OR {a['or']:.2f} ({a.lo:.2f}-{a.hi:.2f}), {pv(a.p)}", fontsize=8.1, color=INK, va="top", weight="bold" if a.p < .05 else "normal")
fig.text(0.257, 0.135, f"remission OR {b['or']:.2f} ({b.lo:.2f}-{b.hi:.2f}), {pv(b.p)}", fontsize=8.1, color=INK, va="top", weight="bold" if b.p < .05 else "normal")
# ------------------------------------------------------------ E forest
head(0.415, 0.47, "E  Rate ratios and long-run odds", "All patients (n = 207); PRS and drug resistance in one model")
COLS = [("relapse rate ratio", "Relapse rate"), ("remission rate ratio", "Remission rate"), ("long-run odds ratio", "Long-run odds")]; ROWS = [("z", "PRS,\nper SD", PRS), ("dr", "Drug\nresistance", DR)]
for j, (q, ttl) in enumerate(COLS):
    ax = fig.add_axes([0.468 + j * 0.079, 0.125, 0.07, 0.2]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9)
    for i, (term, lab, col) in enumerate(ROWS):
        r = E[(E.term == term) & (E.quantity == q)].iloc[0]; s = r.p < .05; ax.plot([r.lo, r.hi], [i, i], color=col, lw=1.8); ax.plot(r.est, i, "o", ms=6.5, color=col, mfc=col if s else "white", mew=1.5)
        ax.text(0.5, i - 0.37, ci(r) + ("*" if s else ""), transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.3, color=INK, weight="bold" if s else "normal")
        if j == 0: ax.text(-0.12, i, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.4, weight="bold", color=col, linespacing=1.05)
    ax.set_xlim(0.15, 10); ax.set_xticks([0.25, 1, 4]); ax.set_xticklabels(["0.25", "1", "4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(1.45, -0.72); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=7.8, length=2.5)
    ax.set_title(ttl, fontsize=8.3, weight="bold", loc="center", pad=2, color=INK)
fig.text(0.415, 0.058, "Ratio (95% CI). Filled and *, P < .05 (Wald test).\nPRS × drug resistance: likelihood-ratio P = .47.", fontsize=7.4, color="#444", va="top", linespacing=1.25)
# ------------------------------------------------------------ F spell lengths
head(0.715, 0.47, "F  Mean spell lengths implied by the model", "PRS −1 and +1 SD; years (95% CI)")
SP = pd.read_csv(O + "immune_prs/39d_spells.csv"); c = fig.add_axes([0.845, 0.175, 0.145, 0.18]); rows = [(0, -1, "Not drug-resistant, −1 SD"), (0, 1, "Not drug-resistant, +1 SD"), (1, -1, "Drug-resistant, −1 SD"), (1, 1, "Drug-resistant, +1 SD")]
for i, (dr_, z_, lab_) in enumerate(rows):
    yy = len(rows) - 1 - i + (0.3 if dr_ == 0 else 0)
    for q, col, dy in [("mean seizure-free spell, y", SF, 0.19), ("mean spell with ongoing seizures, y", ON, -0.19)]:
        r = SP[(SP.dr == dr_) & (SP.z == z_) & (SP.quantity == q)].iloc[0]; c.barh(yy + dy, r.est, height=0.36, color=col, alpha=0.9); c.plot([r.lo, r.hi], [yy + dy, yy + dy], color="#333", lw=0.9); c.text(r.hi + 0.12, yy + dy + (0.05 if dy > 0 else -0.05), f"{r.est:.1f}", va="center", fontsize=7.2, color=col)
    c.text(-0.15, yy, lab_, ha="right", va="center", fontsize=8, color=INK)
c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xlim(0, 6); c.set_xticks([0, 2, 4, 6]); c.tick_params(labelsize=7.8, length=2.5)
a, b = g("z", "seizure-free spell"), g("z", "ongoing-seizure spell")
fig.text(0.715, 0.092, f"+1 vs −1 SD: seizure-free spell × {ci(a)}, {pv(a.p)}", fontsize=7.9, color=SF, va="top", weight="bold"); fig.text(0.715, 0.052, f"spell with ongoing seizures × {ci(b)}, {pv(b.p)}", fontsize=7.9, color=ON, va="top")
fig.savefig(O + "figures/fig_123_markov_merged_v2.png", dpi=250); print("wrote")
