"""The neutrophil-count PRS and drug resistance act on different transitions of the visit-state model."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch, Ellipse
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; F = "/path/to/project/outputs/figures/"; R = pd.read_csv(O + "39d_rate_effects.csv"); S = pd.read_csv(O + "39d_spells.csv")
PRS, DR, SF, ON, GREY = "#6a3d9a", "#b35806", "#2166ac", "#b2182b", "#8a8a8a"
def rr(b, v): return f"{np.exp(b):.2f} ({np.exp(b - 1.96 * np.sqrt(v)):.2f}-{np.exp(b + 1.96 * np.sqrt(v)):.2f})"
P = R[R.spec == "paper covariates"].set_index("term"); z = P.loc["Neutrophil-count PRS, per SD"]; d = P.loc["Drug resistance"]
sig = lambda b, v: abs(b) / np.sqrt(v) > 1.96
fig = plt.figure(figsize=(7.2, 6.3)); gA = fig.add_axes([0.03, 0.56, 0.94, 0.4]); gB = fig.add_axes([0.09, 0.08, 0.37, 0.4]); gC = fig.add_axes([0.66, 0.08, 0.31, 0.4])
# ---- A: state diagram
a = gA; a.set_xlim(0, 10); a.set_ylim(0, 4); a.axis("off"); a.text(0, 3.95, "A  Two transitions, two different factors", fontsize=8, weight="bold", va="top")
for x, lab, col in [(2.1, "Seizure-free", SF), (7.9, "Ongoing\nseizures", ON)]:
    a.add_patch(FancyBboxPatch((x - 1.0, 1.45), 2.0, 1.1, boxstyle="round,pad=0.02,rounding_size=0.18", fc=col, ec="none", alpha=0.92)); a.text(x, 2.0, lab, ha="center", va="center", color="white", fontsize=9.5, weight="bold")
a.add_patch(FancyArrowPatch((3.2, 2.33), (6.8, 2.33), arrowstyle="-|>", mutation_scale=16, lw=2.6, color="#333")); a.add_patch(FancyArrowPatch((6.8, 1.67), (3.2, 1.67), arrowstyle="-|>", mutation_scale=16, lw=2.6, color="#333"))
a.text(5.0, 2.46, "Relapse", ha="center", va="bottom", fontsize=8, weight="bold", color="#333"); a.text(5.0, 1.54, "Remission", ha="center", va="top", fontsize=8, weight="bold", color="#333")
def lab(y, name, b, v, col):
    s = sig(b, v); a.text(5.0, y, f"{name}:  rate × {rr(b, v)}", ha="center", va="center", fontsize=8.2 if s else 7.2, weight="bold" if s else "normal", color=col if s else GREY)
lab(3.25, "Neutrophil-count PRS, per SD", z.b_relapse, z.v_relapse, PRS); lab(2.9, "Drug resistance", d.b_relapse, d.v_relapse, DR)
lab(1.08, "Drug resistance", d.b_remission, d.v_remission, DR); lab(0.73, "Neutrophil-count PRS, per SD", z.b_remission, z.v_remission, PRS)
a.text(5.0, 0.2, "Rate ratios (95% CI) from one model containing both factors, adjusted for ancestry components 1-2 and epilepsy surgery; grey, 95% CI includes 1.", ha="center", fontsize=6.3, color="#555")
# ---- B: rate plane
b = gB; b.set_xscale("log"); b.set_yscale("log"); b.axvline(1, color="#777", ls=":", lw=0.7); b.axhline(1, color="#777", ls=":", lw=0.7); xx = np.array([0.12, 8]); b.plot(xx, xx, color="#bbb", lw=0.8, ls="--")
b.fill_between(xx, [0.12, 0.12], xx, color="#b2182b", alpha=0.045, lw=0)
for spec, ls, al in [("paper covariates", "-", 0.22)]:
    for term, col in [("Neutrophil-count PRS, per SD", PRS), ("Drug resistance", DR)]:
        r = R[(R.spec == spec) & (R.term == term)].iloc[0]; V = np.array([[r.v_relapse, r["cov"]], [r["cov"], r.v_remission]]); w, U = np.linalg.eigh(V); t = np.linspace(0, 2 * np.pi, 200); k = np.sqrt(5.991)
        pts = np.array([r.b_relapse, r.b_remission])[:, None] + U @ (k * np.sqrt(w)[:, None] * np.vstack([np.cos(t), np.sin(t)]))
        if al: b.fill(np.exp(pts[0]), np.exp(pts[1]), color=col, alpha=al, lw=0)
        b.plot(np.exp(pts[0]), np.exp(pts[1]), color=col, lw=1.1, ls=ls); b.plot(np.exp(r.b_relapse), np.exp(r.b_remission), "o" if ls == "-" else "s", ms=4, color=col, mfc=col if ls == "-" else "white")
b.set_xlim(0.45, 4.5); b.set_ylim(0.12, 2.2); b.set_xticks([0.5, 1, 2, 4]); b.set_xticklabels(["0.5", "1", "2", "4"]); b.set_yticks([0.125, 0.25, 0.5, 1, 2]); b.set_yticklabels(["0.125", "0.25", "0.5", "1", "2"]); b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); b.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
b.set_xlabel("Relapse rate ratio  (faster relapse →)"); b.set_ylabel("Remission rate ratio  (← slower remission)"); b.set_title("B  Effect on each rate", loc="left", fontsize=8, weight="bold")
b.text(1.95, 1.05, "Neutrophil-count PRS,\nper SD: faster relapse", color=PRS, fontsize=6.6, ha="left", va="bottom", weight="bold"); b.text(0.47, 0.43, "Drug resistance:\nslower remission", color=DR, fontsize=6.6, ha="left", va="center", weight="bold")
b.text(3.9, 0.145, "more time with\nongoing seizures", color="#b2182b", fontsize=6, ha="right", va="bottom", alpha=0.85); b.text(0.5, 0.57, "no change in burden", color="#999", fontsize=5.8, rotation=40, ha="left", va="bottom")
h = [plt.Line2D([], [], color="#444", marker="o", lw=1.1, ms=4, label="Estimate and 95% confidence region")]; b.legend(handles=h, fontsize=5.8, frameon=False, loc="upper left")
# ---- C: spell lengths
c = gC; rows = [(0, -1, "Not drug-resistant, PRS −1 SD"), (0, 1, "Not drug-resistant, PRS +1 SD"), (1, -1, "Drug-resistant, PRS −1 SD"), (1, 1, "Drug-resistant, PRS +1 SD")]
for i, (dr_, z_, lab_) in enumerate(rows):
    y = len(rows) - 1 - i + (0.7 if dr_ == 0 else 0)
    for q, col, dy in [("mean seizure-free spell, y", SF, 0.13), ("mean spell with ongoing seizures, y", ON, -0.13)]:
        r = S[(S.dr == dr_) & (S.z == z_) & (S.quantity == q)].iloc[0]; c.barh(y + dy, r.est, height=0.24, color=col, alpha=0.9); c.plot([r.lo, r.hi], [y + dy, y + dy], color="#333", lw=0.8); c.text(r.hi + 0.12, y + dy, f"{r.est:.1f}", va="center", fontsize=6.2, color=col)
    c.text(-0.12, y, lab_.replace(", ", "\n"), ha="right", va="center", fontsize=6.5)
c.set_yticks([]); c.spines["left"].set_visible(False); c.set_xlim(0, 6); c.set_xlabel("Mean length of spell, years (95% CI)"); c.set_title("C  What it means for patients", loc="left", fontsize=8, weight="bold", x=-0.72)
c.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=SF, label="Seizure-free spell"), plt.Rectangle((0, 0), 1, 1, color=ON, label="Spell with ongoing seizures")], fontsize=6, frameon=False, loc="center right", bbox_to_anchor=(1.02, 0.5))
for ext in ("png", "pdf"): fig.savefig(F + f"fig_immune_prs_vs_dr_transitions.{ext}", dpi=300)
print("wrote", F + "fig_immune_prs_vs_dr_transitions.png")
