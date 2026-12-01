"""The 3-state seizure-frequency model (42c multistate check) as a diagram."""
import re, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; R = pd.read_csv(O + "immune_prs/42c_results.csv"); R = R[R.id == "M"]; lg = open(O + "immune_prs/42c_log.txt").read()
m = re.search(r"A->B ([\d.]+), B->C ([\d.]+), B->A ([\d.]+), C->B ([\d.]+)", lg); ab, bc, ba, cb = map(float, m.groups()); cnt = re.search(r"from \(rows\) to \(columns\): (.*)", lg).group(1)
g = lambda kind, term: R[(R.analysis.str.contains(kind)) & (R.term == term)].iloc[0]; rr = lambda r: f"{np.exp(r.beta):.2f} ({np.exp(r.beta - 1.96 * r.se):.2f}-{np.exp(r.beta + 1.96 * r.se):.2f})"
PRS, DR, GREY = "#6a3d9a", "#b35806", "#8a8a8a"; SC = ["#2166ac", "#f4a582", "#b2182b"]; SN = ["Seizure-free or\n< 1 per year", "1 per year to\n< 1 per month", "1 per month\nor more"]
fig = plt.figure(figsize=(7.2, 5.9)); a = fig.add_axes([0.02, 0.47, 0.96, 0.5]); a.set_xlim(0, 12); a.set_ylim(0, 5); a.axis("off"); a.text(0.1, 4.95, "A  Three-state model of seizure frequency", fontsize=8, weight="bold", va="top")
xs = [1.9, 6.0, 10.1]
for x, n_, c in zip(xs, SN, SC): a.add_patch(FancyBboxPatch((x - 1.15, 1.9), 2.3, 1.2, boxstyle="round,pad=0.02,rounding_size=0.18", fc=c, ec="none", alpha=0.93)); a.text(x, 2.5, n_, ha="center", va="center", color="white" if c != SC[1] else "#333", fontsize=8.5, weight="bold")
for i, (rw, ri) in enumerate([(ab, ba), (bc, cb)]):
    x0, x1 = xs[i] + 1.3, xs[i + 1] - 1.3
    a.add_patch(FancyArrowPatch((x0, 2.8), (x1, 2.8), arrowstyle="-|>", mutation_scale=13, lw=2.2, color="#333")); a.add_patch(FancyArrowPatch((x1, 2.2), (x0, 2.2), arrowstyle="-|>", mutation_scale=13, lw=2.2, color="#333"))
    a.text((x0 + x1) / 2, 2.9, f"{rw:.2f}/y", ha="center", va="bottom", fontsize=6.8, color="#333"); a.text((x0 + x1) / 2, 2.1, f"{ri:.2f}/y", ha="center", va="top", fontsize=6.8, color="#333")
def lab(y, name, r, col): s = r.p < .05; a.text(6.0, y, f"{name}:  rate × {rr(r)}", ha="center", va="center", fontsize=8 if s else 7.2, weight="bold" if s else "normal", color=col if s else GREY)
a.text(6.0, 4.35, "Worsening (both arrows to the right)", ha="center", fontsize=7.6, weight="bold", color="#333"); lab(3.95, "Neutrophil-count PRS, per SD", g("worsening", "z"), PRS); lab(3.6, "Drug resistance", g("worsening", "dr"), DR)
a.text(6.0, 1.35, "Improving (both arrows to the left)", ha="center", fontsize=7.6, weight="bold", color="#333"); lab(0.95, "Drug resistance", g("improving", "dr"), DR); lab(0.6, "Neutrophil-count PRS, per SD", g("improving", "z"), PRS)
a.text(6.0, 0.1, "Rates per year are for a patient at the mean PRS who is not drug-resistant. Rate ratios (95% CI) apply to both arrows in that direction; grey, 95% CI includes 1.", ha="center", fontsize=6, color="#555")
b = fig.add_axes([0.3, 0.09, 0.42, 0.27]); bw, bi = g("worsening", "z").beta, g("improving", "z").beta; dw, di = g("worsening", "dr").beta, g("improving", "dr").beta; rows = [(0, -1, "Not drug-resistant, PRS −1 SD"), (0, 1, "Not drug-resistant, PRS +1 SD"), (1, -1, "Drug-resistant, PRS −1 SD"), (1, 1, "Drug-resistant, PRS +1 SD")]
print("long-run shares (A, B, C):")
for i, (d_, z_, l_) in enumerate(rows):
    w = np.exp(bw * z_ + dw * d_); im = np.exp(bi * z_ + di * d_); pA = 1.0; pB = pA * ab * w / (ba * im); pC = pB * bc * w / (cb * im); p = np.array([pA, pB, pC]) / (pA + pB + pC); y = len(rows) - 1 - i + (0.35 if d_ == 0 else 0); left = 0; print(f"   {l_}: " + ", ".join(f"{v:.2f}" for v in p))
    for k in range(3): b.barh(y, p[k], left=left, color=SC[k], height=0.62, edgecolor="white", lw=0.5); (b.text(left + p[k] / 2, y, f"{100 * p[k]:.0f}%", ha="center", va="center", fontsize=6.3, color="white" if k != 1 else "#333") if p[k] > 0.06 else None); left += p[k]
    b.text(-0.02, y, l_, ha="right", va="center", fontsize=6.6)
b.set_xlim(0, 1); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("Long-run share of time in each state (model-implied)"); b.set_title("B  What the rates imply", loc="left", fontsize=8, weight="bold", x=-0.68)
b.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=SC[k], label=SN[k].replace("\n", " ")) for k in range(3)], fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5))
fig.text(0.5, 0.012, "210 patients, 991 pairs of consecutive visits with a usable frequency. Panel B shows point estimates without intervals and assumes no PRS × drug-resistance interaction.", ha="center", fontsize=5.9, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_seizure_frequency_multistate.{ext}", dpi=300)
print("observed pairs, from | to:", cnt)
