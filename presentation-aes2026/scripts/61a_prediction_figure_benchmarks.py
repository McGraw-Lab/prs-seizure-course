"""As 59a (kept), with published benchmarks added."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 12, "axes.spines.top": False, "axes.spines.right": False})
NAVY, PRS, ON, GREY = "#14214B", "#6A3D9A", "#B2182B", "#9AA3AF"
d = np.abs(np.random.default_rng(1).normal(0, np.sqrt(2), 400000))
C = lambda r: float(np.mean(1 / (1 + np.exp(-np.log(r) * d))))
r = np.linspace(1, 3.4, 121); c = [C(x) for x in r]
fig, ax = plt.subplots(figsize=(6.4, 5.0), dpi=220)
ax.plot(r, c, color=NAVY, lw=2.2)
ax.axhline(0.70, color=GREY, ls="--", lw=1); ax.text(1.02, 0.705, "C = 0.70, a common minimum for clinical use", color="#5B6675", fontsize=10.5, va="bottom")
ax.axhline(0.50, color=GREY, ls=":", lw=1); ax.text(3.38, 0.505, "chance", color="#5B6675", fontsize=10.5, ha="right", va="bottom")
for x, lab, col, xt, yt in [(1.19, "This study, relapse hazard\nHR 1.19: C 0.55", PRS, 1.32, 0.528), (1.53, "This study, time with\nongoing seizures\nOR 1.53: C 0.61", PRS, 1.03, 0.692)]:
    ax.plot([x], [C(x)], "o", color=col, ms=9, zorder=5); ax.annotate(lab, (x, C(x)), xytext=(xt, yt), color=col, fontsize=10.5, va="top", arrowprops=dict(arrowstyle="-", color=col, lw=0.8))
ax.plot([2.33], [C(2.33)], "s", color=ON, ms=8, zorder=5); ax.annotate("Ratio 2.33 per SD\nneeded for C 0.70", (2.33, C(2.33)), xytext=(2.55, 0.665), color=ON, fontsize=10.5, va="top", arrowprops=dict(arrowstyle="-", color=ON, lw=0.8))
BM = "#B35806"
for x, y, lab, yt, xt in [(1.61, 0.630, "Breast cancer PRS (Mavaddat 2019)\nOR 1.61: observed AUC 0.63", 0.618, 2.12), (1.71, 0.623, "Coronary disease PRS (Inouye 2018)\nHR 1.71: observed C 0.62", 0.572, 1.98)]:
    ax.plot([x], [y], "D", mfc="white", mec=BM, mew=1.8, ms=8, zorder=6); ax.annotate(lab, (x, y), xytext=(xt, yt), color=BM, fontsize=10.5, va="top", arrowprops=dict(arrowstyle="-", color=BM, lw=0.8))
ax.axhline(0.76, color=BM, ls="--", lw=1.2); ax.text(1.02, 0.765, "Coronary disease, clinical risk equations: C 0.76; with PRS 0.78 (Elliott 2020)", color=BM, fontsize=10.5, va="bottom")
ax.set_xlim(1, 3.4); ax.set_ylim(0.48, 0.82); ax.set_xlabel("Hazard ratio or odds ratio per SD of the predictor"); ax.set_ylabel("Concordance (C index) if the effect were known exactly")
fig.tight_layout(); fig.savefig("/path/to/scratch/slides_v2/f_ceiling_bench.png"); print("C", [round(C(x), 3) for x in (1.19, 1.53, 2.33)])
