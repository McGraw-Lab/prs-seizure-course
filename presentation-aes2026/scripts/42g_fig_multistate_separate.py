"""Three-state seizure-frequency model with the PRS and drug-resistance rate ratios estimated separately on each transition (42f)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; T = pd.read_csv(O + "immune_prs/42f_transitions.csv").set_index("transition"); SH = pd.read_csv(O + "immune_prs/42f_shares.csv"); SH = SH[SH.model == "pooled"]
PRS, DR, GREY = "#6a3d9a", "#b35806", "#8a8a8a"; SC = ["#2166ac", "#f4a582", "#b2182b"]; SN = ["Seizure-free or\n< 1 per year", "1 per year to\n< 1 per month", "1 per month\nor more"]
fig = plt.figure(figsize=(7.2, 6.0)); a = fig.add_axes([0.02, 0.46, 0.96, 0.51]); a.set_xlim(0, 12); a.set_ylim(0, 5); a.axis("off"); a.text(0.1, 4.95, "A  Rate ratios estimated separately for each transition", fontsize=8, weight="bold", va="top")
xs = [1.6, 6.0, 10.4]
for x, n_, c in zip(xs, SN, SC): a.add_patch(FancyBboxPatch((x - 1.0, 1.95), 2.0, 1.1, boxstyle="round,pad=0.02,rounding_size=0.18", fc=c, ec="none", alpha=0.93)); a.text(x, 2.5, n_, ha="center", va="center", color="white" if c != SC[1] else "#333", fontsize=8, weight="bold")
def lab(x, y, name, b, s, col, unstable=False):
    if unstable: a.text(x, y, f"{name}: not reliably estimated", ha="center", va="center", fontsize=6.6, color=GREY, style="italic"); return
    e, l, h = np.exp(b), np.exp(b - 1.96 * s), np.exp(b + 1.96 * s); sig = abs(b / s) > 1.96; a.text(x, y, f"{name}: × {e:.2f} ({l:.2f}-{h:.2f})", ha="center", va="center", fontsize=7.6 if sig else 7, weight="bold" if sig else "normal", color=col if sig else GREY)
for i, (kw, ki) in enumerate([("AB", "BA"), ("BC", "CB")]):
    x0, x1 = xs[i] + 1.15, xs[i + 1] - 1.15; xm = (x0 + x1) / 2
    a.add_patch(FancyArrowPatch((x0, 2.78), (x1, 2.78), arrowstyle="-|>", mutation_scale=13, lw=2.2, color="#333")); a.add_patch(FancyArrowPatch((x1, 2.22), (x0, 2.22), arrowstyle="-|>", mutation_scale=13, lw=2.2, color="#333"))
    w = T.loc[kw]; im = T.loc[ki]; un = lambda r: (np.exp(r.dr_beta + 1.96 * r.dr_se) / np.exp(r.dr_beta - 1.96 * r.dr_se)) > 100
    a.text(xm, 4.2, "Worsening", ha="center", fontsize=7.2, weight="bold", color="#333"); lab(xm, 3.8, "PRS per SD", w.z_beta, w.z_se, PRS); lab(xm, 3.42, "Drug resistance", w.dr_beta, w.dr_se, DR, un(w))
    a.text(xm, 1.62, "Improving", ha="center", fontsize=7.2, weight="bold", color="#333"); lab(xm, 1.22, "PRS per SD", im.z_beta, im.z_se, PRS); lab(xm, 0.84, "Drug resistance", im.dr_beta, im.dr_se, DR, un(im))
a.text(6.0, 0.2, "Rate ratios (95% CI) from one model with a separate coefficient on each arrow; grey, 95% CI includes 1. Drug resistance on the two right-hand arrows\ncannot be estimated separately (few patients who are not drug-resistant are ever in those states); only their ratio is identified.", ha="center", fontsize=6, color="#555")
b = fig.add_axes([0.3, 0.09, 0.42, 0.27]); rows = [(0, -1, "Not drug-resistant, PRS −1 SD"), (0, 1, "Not drug-resistant, PRS +1 SD"), (1, -1, "Drug-resistant, PRS −1 SD"), (1, 1, "Drug-resistant, PRS +1 SD")]
for i, (d_, z_, l_) in enumerate(rows):
    y = len(rows) - 1 - i + (0.35 if d_ == 0 else 0); left = 0; x = SH[(SH.dr == d_) & (SH.z == z_)].set_index("state")
    for k, stt in enumerate("ABC"):
        v = x.loc[stt, "est"]; b.barh(y, v, left=left, color=SC[k], height=0.62, edgecolor="white", lw=0.5)
        if v > 0.1: b.text(left + v / 2, y, f"{100 * v:.0f}%\n({100 * x.loc[stt, 'lo']:.0f}-{100 * x.loc[stt, 'hi']:.0f})", ha="center", va="center", fontsize=5.6, color="white" if k != 1 else "#333", linespacing=1.0)
        left += v
    b.text(-0.02, y, l_, ha="right", va="center", fontsize=6.6)
b.set_xlim(0, 1); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlabel("Long-run share of time in each state, % (95% interval)"); b.set_title("B  What the rates imply", loc="left", fontsize=8, weight="bold", x=-0.68)
b.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=SC[k], label=SN[k].replace("\n", " ")) for k in range(3)], fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.02, 0.5))
fig.text(0.5, 0.012, "210 patients, 991 pairs of consecutive visits. Panel B is from the pooled model; the separate model gives the same shares to within 2 percentage points.", ha="center", fontsize=5.9, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_seizure_frequency_multistate_separate.{ext}", dpi=300)
print("ok")
