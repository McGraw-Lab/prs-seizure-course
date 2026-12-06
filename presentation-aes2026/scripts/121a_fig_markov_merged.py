"""One figure for the merged two-state Markov slide of the AES deck."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
G = "/path/to/project/genetic_data/derived/"; TR = G + "prs_corrected/trajectory/"; O = "/path/to/project/outputs/"
PRS, DR, SF, ON, INK = "#6a3d9a", "#b35806", "#2166ac", "#b2182b", "#222b38"
W, H = 12.3, 5.45; fig = plt.figure(figsize=(W, H))
def head(x, y, t): fig.text(x, y, t, fontsize=11.5, weight="bold", va="top", color=INK)
pv = lambda p: "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}").lstrip("0"))
# ------------------------------------------------------------ A timelines (39h)
S = pd.read_csv(G + "immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id", "neutrophil_count.ldpred2_auto"]].rename(columns={"neutrophil_count.ldpred2_auto": "z"})
pat = pd.read_csv(TR + "patient.csv", dtype={"record_id": str}); pat = pat[(pat.parse_fail == 0) & pat.prs_z.notna() & (pat.ilae3_overlap == 0) & (pat.n_usable >= 2) & pat.record_id.isin(S.record_id)].copy(); pat["dr"] = pat.severity4.isin([3, 4]).astype(int); pat = pat.merge(S, on="record_id")
pan = pd.read_csv(TR + "panel_long.csv", dtype={"record_id": str}); pan = pan[pan.record_id.isin(pat.record_id)].sort_values(["record_id", "t_years"]).drop_duplicates(["record_id", "t_years"]); pan["tt"] = pan.t_years - pan.groupby("record_id").t_years.transform("min")
lo, hi = pat.z.quantile([1 / 3, 2 / 3]); pat["third"] = np.where(pat.z <= lo, "low", np.where(pat.z >= hi, "high", "mid")); TMAX = 8
groups = [(0, "low", "Not drug-resistant, bottom third"), (0, "high", "Not drug-resistant, top third"), (1, "low", "Drug-resistant, bottom third"), (1, "high", "Drug-resistant, top third")]
head(0.008, 0.995, "A  Observed visit states, by third of PRS")
gs = fig.add_gridspec(2, 2, left=0.008, right=0.352, top=0.845, bottom=0.135, hspace=0.36, wspace=0.07, height_ratios=[28, 44])
for k, (dr, th, title) in enumerate(groups):
    ax = fig.add_subplot(gs[k // 2, k % 2]); ids = pat[(pat.dr == dr) & (pat.third == th)].record_id; dd = pan[pan.record_id.isin(ids) & pan.state.isin(["S", "O"])]; seq = []
    for rid, x in dd.groupby("record_id"): seq.append((np.mean(x.state.values == "O"), x.tt.values, x.state.values))
    seq.sort(key=lambda q: (q[0], len(q[1])))
    for yy, (_, t, s) in enumerate(seq):
        for i in range(len(t) - 1):
            a_, b_ = min(t[i], TMAX), min(t[i + 1], TMAX)
            if a_ >= TMAX: break
            if s[i] == s[i + 1]: ax.plot([a_, b_], [yy, yy], color=SF if s[i] == "S" else ON, lw=1.7, solid_capstyle="butt")
            else: m = (a_ + b_) / 2; ax.plot([a_, m], [yy, yy], color=SF if s[i] == "S" else ON, lw=1.7, solid_capstyle="butt"); ax.plot([m, b_], [yy, yy], color=SF if s[i + 1] == "S" else ON, lw=1.7, solid_capstyle="butt")
    ax.set_ylim(-1, 28 if dr == 0 else 44); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(0, TMAX); ax.set_xticks([0, 2, 4, 6, 8]); ax.tick_params(labelsize=8.5, length=2.5)
    if k < 2: ax.set_xticklabels([])
    else: ax.set_xlabel("Years since first note", fontsize=9.5)
    ax.set_title(f"n = {len(seq)}; ongoing seizures at {100 * (dd.state == 'O').mean():.0f}% of visits", loc="left", fontsize=8.2, pad=2, color="#333")
    ax.text(0, 1.0 + (0.135 if dr == 0 else 0.086), title, transform=ax.transAxes, fontsize=8.6, weight="bold", va="bottom", color=INK)
fig.legend(handles=[plt.Line2D([], [], color=SF, lw=4, label="Seizure-free"), plt.Line2D([], [], color=ON, lw=4, label="Ongoing seizures")], loc="lower left", ncol=2, frameon=False, fontsize=9.3, bbox_to_anchor=(0.07, -0.012))
# ------------------------------------------------------------ B model-implied curves (121b)
C = pd.read_csv(O + "immune_prs/121b_curves.csv"); head(0.385, 0.995, "B  Curves implied by the model")
LIGHT, DARK = "#b9a3d6", "#4a2377"
for j, (cv, ttl, yl) in enumerate([("ongoing | seizure-free at visit", "After a seizure-free visit (relapse)", "P(ongoing seizures)"), ("seizure-free | ongoing at visit", "After a visit with ongoing seizures (remission)", "P(seizure-free)")]):
    ax = fig.add_axes([0.425, 0.53 - j * 0.395, 0.225, 0.255])
    for d_ in (1, 0):
        for z_, col in ((1, DARK), (-1, LIGHT)):
            x = C[(C.curve == cv) & (C.dr == d_) & (C.z == z_)]; ax.fill_between(x.t, x.lo, x.hi, color=col, alpha=0.13, lw=0); ax.plot(x.t, x.est, color=col, lw=2.2, ls="-" if d_ == 1 else (0, (4, 2)))
    ax.set_xlim(0, 5); ax.set_ylim(0, 1); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"]); ax.tick_params(labelsize=8.5, length=2.5); ax.set_ylabel(yl, fontsize=8.6)
    ax.set_title(ttl, loc="left", fontsize=9.3, weight="bold", pad=4, color=INK)
    if j == 1: ax.set_xlabel("Years after the visit", fontsize=9.5)
    else:
        ax.set_xticklabels([])
        ax.legend(handles=[plt.Line2D([], [], color=DARK, lw=2.2, label="PRS +1 SD"), plt.Line2D([], [], color=LIGHT, lw=2.2, label="PRS −1 SD"), plt.Line2D([], [], color="#555", lw=1.8, label="Drug-resistant"), plt.Line2D([], [], color="#555", lw=1.8, ls=(0, (4, 2)), label="Not drug-resistant")],
                  fontsize=8.2, frameon=False, ncol=2, loc="lower left", bbox_to_anchor=(-0.16, 1.2), handlelength=2.2, columnspacing=1.2, labelspacing=0.3, borderaxespad=0)
# ------------------------------------------------------------ C forest (121b effects)
E = pd.read_csv(O + "immune_prs/121b_effects.csv"); head(0.685, 0.995, "C  Rate ratios and long-run odds")
fig.text(0.685, 0.94, "All patients (n = 207); PRS and drug resistance in one model", fontsize=8.4, color="#444", va="top")
COLS = [("relapse rate ratio", "Relapse rate"), ("remission rate ratio", "Remission rate"), ("long-run odds ratio", "Long-run odds of\nongoing seizures")]; ROWS = [("z", "PRS,\nper SD", PRS), ("dr", "Drug\nresistance", DR)]
for j, (q, ttl) in enumerate(COLS):
    ax = fig.add_axes([0.748 + j * 0.085, 0.6, 0.075, 0.2]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.9)
    for i, (term, lab, col) in enumerate(ROWS):
        r = E[(E.term == term) & (E.quantity == q)].iloc[0]; s = r.p < .05; ax.plot([r.lo, r.hi], [i, i], color=col, lw=1.8); ax.plot(r.est, i, "o", ms=7, color=col, mfc=col if s else "white", mew=1.5)
        ax.text(0.5, i - 0.36, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("*" if s else ""), transform=ax.get_yaxis_transform(), ha="center", va="center", fontsize=7.6, color=INK, weight="bold" if s else "normal")
        if j == 0: ax.text(-0.12, i, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=8.8, weight="bold", color=col, linespacing=1.05)
    ax.set_xlim(0.15, 10); ax.set_xticks([0.25, 1, 4]); ax.set_xticklabels(["0.25", "1", "4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(1.45, -0.7); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=8, length=2.5)
    ax.set_title(ttl, fontsize=8.6, weight="bold", loc="center", pad=3, color=INK, linespacing=1.05)
fig.text(0.685, 0.525, "Ratio (95% CI). Filled marker and *, P < .05 (Wald test).\nPRS × drug resistance interaction: likelihood-ratio P = .47.", fontsize=7.4, color="#444", va="top")
# ------------------------------------------------------------ D spell lengths (39d spells; ratios from 121b)
head(0.685, 0.45, "D  Mean spell lengths implied by the model")
SP = pd.read_csv(O + "immune_prs/39d_spells.csv"); c = fig.add_axes([0.825, 0.2, 0.165, 0.19]); rows = [(0, -1, "Not drug-resistant, −1 SD"), (0, 1, "Not drug-resistant, +1 SD"), (1, -1, "Drug-resistant, −1 SD"), (1, 1, "Drug-resistant, +1 SD")]
for i, (dr_, z_, lab_) in enumerate(rows):
    yy = len(rows) - 1 - i + (0.3 if dr_ == 0 else 0)
    for q, col, dy in [("mean seizure-free spell, y", SF, 0.19), ("mean spell with ongoing seizures, y", ON, -0.19)]:
        r = SP[(SP.dr == dr_) & (SP.z == z_) & (SP.quantity == q)].iloc[0]; c.barh(yy + dy, r.est, height=0.36, color=col, alpha=0.9); c.plot([r.lo, r.hi], [yy + dy, yy + dy], color="#333", lw=0.9); c.text(r.hi + 0.12, yy + dy + (0.05 if dy > 0 else -0.05), f"{r.est:.1f}", va="center", fontsize=7.2, color=col)
    c.text(-0.15, yy, lab_, ha="right", va="center", fontsize=8.2, color=INK)
c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xlim(0, 6); c.set_xticks([0, 2, 4, 6]); c.tick_params(labelsize=8, length=2.5); c.set_xlabel("Years (95% CI)", fontsize=8.4, labelpad=1)
g = lambda term, q: E[(E.term == term) & E.quantity.str.startswith(q)].iloc[0]; a, b = g("z", "seizure-free spell"), g("z", "ongoing-seizure spell")
fig.text(0.685, 0.085, "PRS +1 vs −1 SD (Wald test):", fontsize=8.2, weight="bold", color=INK, va="top")
fig.text(0.685, 0.052, f"seizure-free spell × {a.est:.2f} ({a.lo:.2f}-{a.hi:.2f}), {pv(a.p)}", fontsize=8.2, color=SF, va="top")
fig.text(0.685, 0.019, f"spell with ongoing seizures × {b.est:.2f} ({b.lo:.2f}-{b.hi:.2f}), {pv(b.p)}", fontsize=8.2, color=ON, va="top")
fig.savefig(O + "figures/fig_121_markov_merged.png", dpi=250); print("wrote")
