"""131d (kept) reduced for the simplified deck v49."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, shutil
T = "/path/to/scratch/slides_v2/"; O = "/path/to/project/outputs/immune_prs/"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
SF, ON, GREY, NAVY, PRS, DRC, ASM = "#2166AC", "#B2182B", "#8A93A0", "#1B2A41", "#6A3D9A", "#B35806", "#1B7837"
e = pd.read_csv(O + "92_asm_tv_effects.csv"); y = pd.read_csv(O + "92_asm_by_year.csv")
def g(model, s, spec, term, q): r = e[(e.model == model) & (e.set == s) & (e.spec == spec) & (e.term == term) & (e.quantity == q)].iloc[0]; return r.effect, r.lo, r.hi, r.p
def pf(p): return "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}")).replace("0.", ".")
fig = plt.figure(figsize=(12.3, 5.55)); FS = 9.2
# ---------------------------------------------------------------- A approach
ax = fig.add_axes([0.012, 0.565, 0.355, 0.335]); ax.set_xlim(-0.15, 6.2); ax.set_ylim(-0.35, 4.3); ax.axis("off")
fig.text(0.012, 0.955, "A  Approach: ASM count in force (illustrative patient)", fontsize=FS + 0.8, fontweight="bold", color=NAVY)
vis = [0, 0.55, 1.1, 1.7, 2.3, 2.9, 3.5, 4.1, 4.8, 5.5]; st = ["O", "S", "S", "O", "S", "S", "O", "O", "S", "S"]; seiz = [0.2, 1.45, 3.05, 3.75]; cnt_t = [0, 1.7, 4.1, 6.0]; cnt = [1, 2, 3]
for a, b in [(0.2, 1.45), (1.45, 3.05), (3.75, 6.0)]: ax.add_patch(plt.Rectangle((a, 2.2), b - a, 0.5, color="#DCE8F5", lw=0))
ax.text(-0.12, 4.15, "Visit state", fontsize=FS - 0.6, color="#444", va="center"); ax.text(-0.12, 3.05, "Seizure-free spells (shaded) and dated seizures", fontsize=FS - 0.6, color="#444", va="center")
for t, s_ in zip(vis, st): ax.plot([t], [3.65], marker="o", ms=7.5, color=SF if s_ == "S" else ON, ls="none")
for t in seiz: ax.plot([t, t], [2.12, 2.78], color=ON, lw=2.2)
for i in range(3): ax.plot([cnt_t[i], cnt_t[i + 1]], [0.45 + 0.5 * (cnt[i] - 1)] * 2, color=ASM, lw=2.6, solid_capstyle="butt"); ax.text(cnt_t[i] + 0.06, 0.45 + 0.5 * (cnt[i] - 1) + 0.13, f"{cnt[i]} ASM" + ("s" if cnt[i] > 1 else ""), fontsize=FS - 0.6, color=ASM, fontweight="bold")
for i in (1, 2): ax.plot([cnt_t[i]] * 2, [0.45 + 0.5 * (cnt[i - 1] - 1), 0.45 + 0.5 * (cnt[i] - 1)], color=ASM, lw=2.6)
ax.text(-0.12, 1.72, "ASM count in force (most recent medication list)", fontsize=FS - 0.6, color="#444", va="center")
ax.annotate("", xy=(1.7, 1.0), xytext=(1.47, 2.1), arrowprops=dict(arrowstyle="->", color="#444", lw=1)); ax.plot([0, 6.0], [-0.05, -0.05], color="#888", lw=0.8)
for t in range(7): ax.plot([t, t], [-0.05, -0.13], color="#888", lw=0.8); ax.text(t, -0.2, str(t), ha="center", va="top", fontsize=FS - 1.2, color="#555")
ax.text(6.15, -0.2, "y", ha="left", va="top", fontsize=FS - 1.2, color="#555")
fig.text(0.012, 0.455, "A drug added after a relapse enters the count at the next medication\nlist: it applies to the spell that follows, not to the relapse that prompted it.\nCox: count in force on each day at risk.  Count model: mean count in\nforce.  Markov: count at the start of each visit interval.", fontsize=FS - 0.7, color="#333", va="top", linespacing=1.35)
fig.lines.extend([plt.Line2D([0.20, 0.215], [0.513, 0.513], color=ON, lw=0, marker="o", ms=5, transform=fig.transFigure)])
fig.text(0.012, 0.513, "Visit:", fontsize=FS - 1, color="#444", va="center"); fig.lines.extend([plt.Line2D([0.045], [0.513], color=SF, lw=0, marker="o", ms=5.5, transform=fig.transFigure), plt.Line2D([0.118], [0.513], color=ON, lw=0, marker="o", ms=5.5, transform=fig.transFigure)])
fig.lines.pop(0); fig.text(0.052, 0.513, "seizure-free", fontsize=FS - 1, color="#444", va="center"); fig.text(0.125, 0.513, "ongoing seizures", fontsize=FS - 1, color="#444", va="center"); fig.lines.extend([plt.Line2D([0.215, 0.215], [0.502, 0.526], color=ON, lw=2, transform=fig.transFigure)]); fig.text(0.222, 0.513, "dated seizure", fontsize=FS - 1, color="#444", va="center")
# ---------------------------------------------------------------- B count by year
fig.text(0.012, 0.315, "B  Mean ASM count over follow-up, by PRS half", fontsize=FS + 0.8, fontweight="bold", color=NAVY)
ax = fig.add_axes([0.045, 0.085, 0.215, 0.205])
for dr, col in ((1, DRC), (0, SF)):
    for half, ls, mk in (("upper half", "-", "o"), ("lower half", "--", "s")):
        d = y[(y.dr == dr) & (y["half"] == half) & (y.yr <= 6)].sort_values("yr"); ax.errorbar(d.yr + 0.5, d["mean"], yerr=d.se, color=col, ls=ls, marker=mk, ms=3.5, lw=1.4, elinewidth=0.8, mfc=col if half == "upper half" else "white")
ax.set_ylim(0.5, 3.6); ax.set_xlim(0, 7); ax.set_xticks(range(0, 8)); ax.set_xlabel("Years since first note", fontsize=FS - 0.8, labelpad=1); ax.set_ylabel("Strict ASMs (mean, SE)", fontsize=FS - 0.8); ax.tick_params(labelsize=FS - 1.2)
tx = fig.add_axes([0.272, 0.085, 0.11, 0.205]); tx.axis("off"); tx.set_xlim(0, 1); tx.set_ylim(0, 1)
tx.text(0, 0.95, "Drug-resistant", color=DRC, fontsize=FS - 0.8, fontweight="bold", va="top"); tx.text(0, 0.80, "Not drug-resistant", color=SF, fontsize=FS - 0.8, fontweight="bold", va="top")
tx.plot([0.0, 0.2], [0.58, 0.58], color="#444", lw=1.4); tx.plot([0.1], [0.58], marker="o", ms=3.5, color="#444"); tx.text(0.25, 0.58, "PRS upper half", fontsize=FS - 1.2, va="center")
tx.plot([0.0, 0.2], [0.44, 0.44], color="#444", lw=1.4, ls="--"); tx.plot([0.1], [0.44], marker="s", ms=3.5, mfc="white", color="#444"); tx.text(0.25, 0.44, "PRS lower half", fontsize=FS - 1.2, va="center")
tx.text(0, 0.28, "PRS vs mean count:\nDR r = −.04 (P = .66)\nnot DR r = +.12 (P = .26)", fontsize=FS - 1.2, va="top", color="#333", linespacing=1.3)
# ---------------------------------------------------------------- forests
def panel(x0, y0, w, h, title, rows, xlim, ticks, xlabel, tf=0.50):
    """rows: list of (est, lo, hi, p, colour) or None (spacer)"""
    n = len(rows); ax = fig.add_axes([x0, y0, w * (1 - tf), h]); ax.set_ylim(n - 0.5, -0.5); ax.set_xscale("log"); ax.set_xlim(*xlim); ax.axvline(1, color="black", lw=0.8, ls=":")
    ax.set_xticks(list(ticks)); ax.set_xticklabels([str(t) for t in ticks], fontsize=FS - 1.2); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel(xlabel, fontsize=FS - 1, labelpad=1)
    ax.set_title(title, fontsize=FS, fontweight="bold", loc="left", pad=5, color=NAVY); at = fig.add_axes([x0 + w * (1 - tf), y0, w * tf, h]); at.set_ylim(n - 0.5, -0.5); at.set_xlim(0, 1); at.axis("off")
    for i, r in enumerate(rows):
        if r is None: continue
        est, lo, hi, p, c = r; sig = p < .05; ax.plot([max(lo, xlim[0]), min(hi, xlim[1])], [i, i], color=c, lw=1.6); ax.plot([est], [i], marker="s", ms=6, mfc=c if sig else "white", mec=c, mew=1.4, ls="none")
        if lo < xlim[0]: ax.plot([xlim[0]], [i], marker="<", ms=4, color=c)
        if hi > xlim[1]: ax.plot([xlim[1]], [i], marker=">", ms=4, color=c)
        at.text(0.04, i, f"{est:.2f} ({lo:.2f}-{hi:.2f})" + ("*" if sig else ""), va="center", ha="left", fontsize=FS - 0.6, fontweight="bold" if sig else "normal")
def labels(x0, y0, w, h, labs):
    al = fig.add_axes([x0, y0, w, h]); al.set_ylim(len(labs) - 0.5, -0.5); al.set_xlim(0, 1); al.axis("off")
    for i, (t, bold, col) in enumerate(labs): al.text(0.0 if bold else 0.06, i, t, va="center", fontsize=FS - 0.4, fontweight="bold" if bold else "normal", color=col)
B_ = pd.read_csv("/path/to/project/outputs/immune_prs/131b_asm.csv")
def gb(regime, s, term, spec):
    r = B_[(B_.regime == regime) & (B_.set == s) & (B_.term == term) & (B_.spec.str.startswith(spec))]
    if not len(r) or pd.isna(r.iloc[0].est): return None
    r = r.iloc[0]; return (r.est, r.lo, r.hi, r.p)
LC, HC = "#5B6675", "#E08214"
SETS = [("All patients", "All patients"), ("Drug-resistant", "Drug-resistant"), ("Not drug-resistant", "Not drug-resistant")]
X0 = 0.395; fig.text(X0, 0.955, "C  PRS per SD, without and with the ASM count in the model", fontsize=FS + 0.8, fontweight="bold", color=NAVY)
labs = []; rl = []; rh = []; rm = []
for s, lab in SETS[:2]:
    labs += [(lab, True, "black"), ("without ASM count", False, GREY), ("with ASM count", False, PRS)]
    rl += [None, gb("L", s, "PRS per SD", "without") + (GREY,), gb("L", s, "PRS per SD", "with ASM") + (LC,)]; rh += [None, gb("H", s, "PRS per SD", "without") + (GREY,), gb("H", s, "PRS per SD", "with mean") + (HC,)]
    rm += [None, g("Markov", s, "M0", "PRS per SD", "odds") + (GREY,), g("Markov", s, "M1", "PRS per SD", "odds") + (PRS,)]
yC, hC = 0.49, 0.34; labs = labs[:6]; rl = rl[:6]; rh = rh[:6]; rm = rm[:6]; labels(X0, yC, 0.135, hC, labs)
panel(X0 + 0.135, yC, 0.155, hC, "Low end: relapse hazard,\nmonthly+ intervals censored", rl, (0.8, 2.6), (1, 1.5, 2), "", tf=0.56)
panel(X0 + 0.295, yC, 0.155, hC, "High end: seizure count,\nimputed diary", rh, (0.8, 2.6), (1, 1.5, 2), "", tf=0.56)
panel(X0 + 0.455, yC, 0.15, hC, "Long-run odds of ongoing\nseizures (Markov)", rm, (0.8, 2.8), (1, 1.5, 2), "", tf=0.56)
fig.text(X0, 0.405, "D  One additional ASM in force: a marker of treatment intensity, not an estimate of drug effect", fontsize=FS + 0.8, fontweight="bold", color=NAVY)
labs = [(s, False, "black") for s, _ in SETS]; yD, hD = 0.125, 0.175; labels(X0, yD, 0.095, hD, labs)
def rows_(regime, spec, col): return [(gb(regime, s, "one additional ASM", spec) + (col,)) if gb(regime, s, "one additional ASM", spec) else None for s, _ in SETS]
panel(X0 + 0.092, yD, 0.12, hD, "Low end,\nbetween patients", rows_("L", "between", LC), (0.08, 3.5), (0.25, 1, 2), "HR per drug", tf=0.6)
panel(X0 + 0.217, yD, 0.12, hD, "Low end,\nwithin patient", rows_("L", "within", LC), (0.08, 3.5), (0.25, 1, 2), "HR per drug", tf=0.6)
panel(X0 + 0.342, yD, 0.12, hD, "High end,\nbetween patients", rows_("H", "between", HC), (0.08, 3.5), (0.25, 1, 2), "Ratio per drug", tf=0.6)
panel(X0 + 0.467, yD, 0.118, hD, "Relapse rate\n(Markov)", [g("Markov", s, "M1", "ASM count, per drug", "relapse") + (ASM,) for s, _ in SETS], (0.3, 3.8), (0.5, 1, 2), "Rate ratio per drug", tf=0.6)
fig.text(X0, 0.045, "Filled and *, P < .05 (Wald). All-patient models adjust for drug resistance. Low end: 139 patients, 216 relapses.\nHigh end: 181 patients, about 19 500 seizures per diary; a count model has no within-patient contrast.", fontsize=FS - 1.6, linespacing=1.25, color="#5B6675", va="top")
fig.savefig("/path/to/scratch/v32/f_asm_simple_full.png", dpi=220)
from PIL import Image
im = Image.open("/path/to/scratch/v32/f_asm_simple_full.png"); W_, H_ = im.size
im.crop((0, 0, int(0.385 * W_), int(0.52 * H_))).save("/path/to/scratch/v32/f_asm_simple_A.png"); im.crop((int(0.39 * W_), 0, W_, int(0.565 * H_))).save("/path/to/scratch/v32/f_asm_simple_C.png")
shutil.copy("/path/to/scratch/v32/f_asm_simple_C.png", "/path/to/project/outputs/figures/fig_141_asm_simple.png"); print("ok")
