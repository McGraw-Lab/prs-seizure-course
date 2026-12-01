"""Figure for the C-index slide. Out-of-fold C index of the clinical model and of the clinical model plus the neutrophil-count PRS, for relapse and for time with ongoing seizures, in drug-resistant and in all patients, with."""
import pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, shutil
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})
d = pd.read_csv("/path/to/project/outputs/immune_prs/70_cindex.csv"); PRS, GREY, INK, NAVY, BM = "#6A3D9A", "#7E8794", "#222B38", "#14214B", "#B35806"
g = lambda c, q: d[(d.cell == c) & (d.quantity == q)].iloc[0]
ROWS = [("Relapse (recurrent-event Cox model)", None), ("Drug-resistant patients", "relapse hazard, drug-resistant"), ("All patients", "relapse hazard, all patients"), ("Time with ongoing seizures (two-state model)", None), ("Drug-resistant patients", "time with ongoing seizures, drug-resistant"), ("All patients", "time with ongoing seizures, all patients"), ("Published reference", None), ("Coronary disease (Elliott 2020)", "REF")]
fig, ax = plt.subplots(figsize=(9.6, 5.2), dpi=220); n = len(ROWS)
for i, (lab, c) in enumerate(ROWS):
    y = n - i
    if c is None: ax.text(-0.045, y, lab, fontweight="bold", color=BM if lab.startswith("Published") else NAVY, va="center", ha="left"); continue
    ax.text(-0.03, y, lab, va="center", ha="left", color=INK, fontsize=10)
    if c == "REF": a, b, col, gl = (0.76, 0.75, 0.77), (0.78, 0.77, 0.79), BM, "+0.020 (+0.010 to +0.030)"
    else: A, B, G = g(c, "clinical"), g(c, "clinical_plus_prs"), g(c, "gain"); a, b, col = (A.est, A.lo, A.hi), (B.est, B.lo, B.hi), PRS; gl = "%+.3f (%+.3f to %+.3f)" % (G.est, G.lo, G.hi)
    ax.plot([a[1], a[2]], [y + 0.14, y + 0.14], color=GREY, lw=1.5); ax.plot([a[0]], [y + 0.14], "s", color=GREY, ms=7); ax.plot([b[1], b[2]], [y - 0.14, y - 0.14], color=col, lw=1.5); ax.plot([b[0]], [y - 0.14], "D", color=col, ms=7)
    ax.text(0.895, y, "%.2f" % a[0], va="center", ha="center", color=GREY, fontweight="bold"); ax.text(0.965, y, "%.2f" % b[0], va="center", ha="center", color=col, fontweight="bold"); ax.text(1.135, y, gl, va="center", ha="center", color=INK)
for x, t, col in [(0.895, "Clinical", GREY), (0.965, "+ PRS", PRS), (1.135, "Gain (95% CI)", INK)]: ax.text(x, n + 0.9, t, ha="center", va="center", fontweight="bold", color=col, fontsize=10)
ax.axvline(0.5, ymax=0.93, color="#9AA3AF", ls=":", lw=1); ax.text(0.5, 0.35, "chance", ha="center", color="#5B6675", fontsize=9)
ax.set_xlim(-0.05, 1.28); ax.set_ylim(0.2, n + 1.3); ax.set_yticks([]); ax.set_xticks([0.3, 0.4, 0.5, 0.6, 0.7, 0.8]); ax.spines["bottom"].set_bounds(0.28, 0.85); ax.set_xlabel("C index (out of fold)", x=0.49, ha="center")
h = [plt.Line2D([], [], marker="s", ls="", color=GREY, ms=7, label="Clinical covariates"), plt.Line2D([], [], marker="D", ls="", color=PRS, ms=7, label="Clinical covariates + neutrophil-count PRS")]; ax.legend(handles=h, frameon=False, fontsize=9.5, loc="lower left", bbox_to_anchor=(0.0, -0.17), ncol=2)
fig.subplots_adjust(left=0.01, right=0.99, top=0.98, bottom=0.14); F = "/path/to/project/outputs/figures/immune_prs_70_cindex_gain.png"; fig.savefig(F); shutil.copy(F, "/path/to/scratch/slides_v2/f_cgain.png"); print("ok")
