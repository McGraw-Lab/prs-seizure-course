"""The two combined figures for the supplement."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
G = "/path/to/project/genetic_data/derived/"; TR = G + "prs_corrected/trajectory/"; O = "/path/to/project/outputs/"; F = O + "figures/"
PRS, DR, SF, ON, GREY = "#6a3d9a", "#b35806", "#2166ac", "#b2182b", "#8a8a8a"
# ============================================================ eFigure 7
R = pd.read_csv(O + "immune_prs/39d_rate_effects.csv"); P = pd.read_csv(O + "immune_prs/39c_prs_by_process.csv"); P = P[(P.outcome_model == "Model A") & (P.model == "DR main effect")]
Pp = R[R.spec == "paper covariates"].set_index("term"); z = Pp.loc["Neutrophil-count PRS, per SD"]; d = Pp.loc["Drug resistance"]
rr = lambda b, v: f"{np.exp(b):.2f} ({np.exp(b - 1.96 * np.sqrt(v)):.2f}-{np.exp(b + 1.96 * np.sqrt(v)):.2f})"; sig = lambda b, v: abs(b) / np.sqrt(v) > 1.96
fig = plt.figure(figsize=(7.2, 5.6)); a = fig.add_axes([0.03, 0.5, 0.94, 0.47]); a.set_xlim(0, 10); a.set_ylim(0, 4); a.axis("off"); a.text(0, 3.95, "A  Visit-state model", fontsize=8, weight="bold", va="top")
for x, lab, col in [(2.1, "Seizure-free", SF), (7.9, "Ongoing\nseizures", ON)]:
    a.add_patch(FancyBboxPatch((x - 1.0, 1.45), 2.0, 1.1, boxstyle="round,pad=0.02,rounding_size=0.18", fc=col, ec="none", alpha=0.92)); a.text(x, 2.0, lab, ha="center", va="center", color="white", fontsize=9.5, weight="bold")
a.add_patch(FancyArrowPatch((3.2, 2.33), (6.8, 2.33), arrowstyle="-|>", mutation_scale=16, lw=2.6, color="#333")); a.add_patch(FancyArrowPatch((6.8, 1.67), (3.2, 1.67), arrowstyle="-|>", mutation_scale=16, lw=2.6, color="#333"))
a.text(5.0, 2.46, "Relapse", ha="center", va="bottom", fontsize=8, weight="bold", color="#333"); a.text(5.0, 1.54, "Remission", ha="center", va="top", fontsize=8, weight="bold", color="#333")
def lab(y, name, b, v, col): s = sig(b, v); a.text(5.0, y, f"{name}:  rate × {rr(b, v)}", ha="center", va="center", fontsize=8 if s else 7.2, weight="bold" if s else "normal", color=col if s else GREY)
lab(3.3, "Neutrophil-count PRS, per SD", z.b_relapse, z.v_relapse, PRS); lab(2.95, "Drug resistance", d.b_relapse, d.v_relapse, DR); lab(1.05, "Drug resistance", d.b_remission, d.v_remission, DR); lab(0.7, "Neutrophil-count PRS, per SD", z.b_remission, z.v_remission, PRS)
a.text(5.0, 0.22, "Rate ratios (95% CI), primary covariates; grey, 95% CI includes 1.", ha="center", fontsize=6.3, color="#555")
SPECS = [("paper", "Primary covariates", True), ("clinical set + PC1-2", "Clinical covariates", False)]; ROWS = [("PRS, all patients", "Neutrophil-count PRS, per SD", PRS), ("Drug resistance", "Drug resistance", DR)]
COLS = [("relapse rate ratio", "Relapse rate", "seizure-free → ongoing seizures", "Rate ratio (95% CI)"), ("remission rate ratio", "Remission rate", "ongoing seizures → seizure-free", "Rate ratio (95% CI)"), ("long-run odds ratio", "Burden of ongoing seizures", "long-run odds of ongoing seizures", "Odds ratio (95% CI)")]
ypos = {}; y = 0
for term, _, _ in ROWS:
    for key, _, _ in SPECS: ypos[(term, key)] = y; y += 1
    y += 0.6
for j, (q, ttl, sub, xl) in enumerate(COLS):
    ax = fig.add_axes([0.215 + j * 0.262, 0.09, 0.24, 0.3]); ax.set_xscale("log"); ax.axvline(1, color="#777", ls=":", lw=0.8)
    for term, lab_, col in ROWS:
        for key, slab, filled in SPECS:
            r = P[(P.term == term) & (P.quantity == q) & P.spec.str.startswith(key)].iloc[0]; e, l, h = np.exp(r.beta), np.exp(r.beta - 1.96 * r.se), np.exp(r.beta + 1.96 * r.se); yy = ypos[(term, key)]
            ax.plot([l, h], [yy, yy], color=col, lw=1.4); ax.plot(e, yy, "o" if filled else "s", ms=5, color=col, mfc=col if filled else "white", mew=1.2); ax.text(h * 1.08, yy, f"{e:.2f} ({l:.2f}-{h:.2f})", va="center", ha="left", fontsize=6.2, color="#222")
            if j == 0: ax.text(-0.04, yy, slab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.6, color="#333")
    ax.set_xlim(0.12, 130); ax.set_xticks([0.25, 1, 4]); ax.set_xticklabels(["0.25", "1", "4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(y - 0.9, -1.1); ax.set_yticks([]); ax.spines["left"].set_visible(False)
    ax.set_title(ttl, fontsize=7.8, weight="bold", loc="left", pad=13); ax.text(0, 1.0, sub, transform=ax.transAxes, fontsize=5.9, color="#555", va="bottom"); ax.set_xlabel(xl, fontsize=6.8)
    if j == 0:
        for term, lab_, col in ROWS: ax.text(-0.78, ypos[(term, "paper")] - 0.75, lab_, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7.2, weight="bold", color=col)
        ax.text(-0.78, 1.33, "B  Both covariate sets", transform=ax.transAxes, fontsize=8, weight="bold", va="bottom")
for ext in ("png", "pdf"): fig.savefig(F + f"fig_efig_prs_dr_transitions.{ext}", dpi=300)
plt.close(fig)
# ============================================================ eFigure 8
S = pd.read_csv(G + "immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id", "neutrophil_count.ldpred2_auto"]].rename(columns={"neutrophil_count.ldpred2_auto": "z"})
pat = pd.read_csv(TR + "patient.csv", dtype={"record_id": str}); pat = pat[(pat.parse_fail == 0) & pat.prs_z.notna() & (pat.ilae3_overlap == 0) & (pat.n_usable >= 2) & pat.record_id.isin(S.record_id)].copy(); pat["dr"] = pat.severity4.isin([3, 4]).astype(int); pat = pat.merge(S, on="record_id")
pan = pd.read_csv(TR + "panel_long.csv", dtype={"record_id": str}); pan = pan[pan.record_id.isin(pat.record_id)].sort_values(["record_id", "t_years"]).drop_duplicates(["record_id", "t_years"]); pan["tt"] = pan.t_years - pan.groupby("record_id").t_years.transform("min")
lo, hi = pat.z.quantile([1 / 3, 2 / 3]); pat["third"] = np.where(pat.z <= lo, "low", np.where(pat.z >= hi, "high", "mid")); TMAX = 8
groups = [(0, "low", "Not drug-resistant, PRS bottom third"), (0, "high", "Not drug-resistant, PRS top third"), (1, "low", "Drug-resistant, PRS bottom third"), (1, "high", "Drug-resistant, PRS top third")]
fig = plt.figure(figsize=(7.2, 4.9)); gs = fig.add_gridspec(2, 2, left=0.02, right=0.6, top=0.86, bottom=0.11, hspace=0.42, wspace=0.07, height_ratios=[28, 44]); fig.text(0.02, 0.975, "A  Observed visit states by patient", fontsize=8, weight="bold", va="top")
for k, (dr, th, title) in enumerate(groups):
    ax = fig.add_subplot(gs[k // 2, k % 2]); ids = pat[(pat.dr == dr) & (pat.third == th)].record_id; dd = pan[pan.record_id.isin(ids) & pan.state.isin(["S", "O"])]; n_so = n_os = 0; t_s = t_o = 0.0; seq = []
    for rid, x in dd.groupby("record_id"):
        t = x.tt.values; s = x.state.values; seq.append((np.mean(s == "O"), t, s))
        for i in range(len(t) - 1):
            g_ = t[i + 1] - t[i]
            if s[i] == "S": t_s += g_; n_so += s[i + 1] == "O"
            else: t_o += g_; n_os += s[i + 1] == "S"
    seq.sort(key=lambda q: (q[0], len(q[1])))
    for yy, (_, t, s) in enumerate(seq):
        for i in range(len(t) - 1):
            a_, b_ = min(t[i], TMAX), min(t[i + 1], TMAX)
            if a_ >= TMAX: break
            if s[i] == s[i + 1]: ax.plot([a_, b_], [yy, yy], color=SF if s[i] == "S" else ON, lw=1.5, solid_capstyle="butt")
            else: m = (a_ + b_) / 2; ax.plot([a_, m], [yy, yy], color=SF if s[i] == "S" else ON, lw=1.5, solid_capstyle="butt"); ax.plot([m, b_], [yy, yy], color=SF if s[i + 1] == "S" else ON, lw=1.5, solid_capstyle="butt")
    ax.set_ylim(-1, 28 if dr == 0 else 44); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(0, TMAX); ax.set_xticks([0, 2, 4, 6, 8]); ax.tick_params(labelsize=6, length=2)
    if k < 2: ax.set_xticklabels([])
    else: ax.set_xlabel("Years since first note", fontsize=6.6)
    ax.set_title(f"{len(seq)} patients; ongoing seizures at {100 * (dd.state == 'O').mean():.0f}% of visits\nrelapses {n_so / t_s:.2f}/y; remissions {n_os / t_o:.2f}/y", loc="left", fontsize=5.7, linespacing=1.3, pad=2, color="#333"); ax.text(0, 1.0 + (0.21 if dr == 0 else 0.135), title, transform=ax.transAxes, fontsize=6.8, weight="bold", va="bottom")
fig.legend(handles=[plt.Line2D([], [], color=SF, lw=3, label="Seizure-free"), plt.Line2D([], [], color=ON, lw=3, label="Ongoing seizures")], loc="lower left", ncol=2, frameon=False, fontsize=6.6, bbox_to_anchor=(0.14, -0.005))
SP = pd.read_csv(O + "immune_prs/39d_spells.csv"); c = fig.add_axes([0.8, 0.11, 0.19, 0.72]); rows = [(0, -1, "Not drug-resistant\nPRS −1 SD"), (0, 1, "Not drug-resistant\nPRS +1 SD"), (1, -1, "Drug-resistant\nPRS −1 SD"), (1, 1, "Drug-resistant\nPRS +1 SD")]
for i, (dr_, z_, lab_) in enumerate(rows):
    yy = len(rows) - 1 - i + (0.5 if dr_ == 0 else 0)
    for q, col, dy in [("mean seizure-free spell, y", SF, 0.14), ("mean spell with ongoing seizures, y", ON, -0.14)]:
        r = SP[(SP.dr == dr_) & (SP.z == z_) & (SP.quantity == q)].iloc[0]; c.barh(yy + dy, r.est, height=0.26, color=col, alpha=0.9); c.plot([r.lo, r.hi], [yy + dy, yy + dy], color="#333", lw=0.8); c.text(r.hi + 0.15, yy + dy, f"{r.est:.1f}", va="center", fontsize=6.2, color=col)
    c.text(-0.15, yy, lab_, ha="right", va="center", fontsize=6.4)
c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xlim(0, 6); c.set_xticks([0, 2, 4, 6]); c.set_xlabel("Mean spell length, y (95% CI)", fontsize=6.6); fig.text(0.66, 0.975, "B  Spell lengths implied by the model", fontsize=8, weight="bold", va="top")
c.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=SF, label="Seizure-free spell"), plt.Rectangle((0, 0), 1, 1, color=ON, label="Spell with ongoing seizures")], fontsize=6, frameon=False, loc="upper right", bbox_to_anchor=(1.03, 1.14))
for ext in ("png", "pdf"): fig.savefig(F + f"fig_efig_prs_dr_timelines.{ext}", dpi=300)
print("wrote both figures")
