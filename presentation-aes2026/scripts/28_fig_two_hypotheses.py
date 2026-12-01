"""Manuscript Figure 2."""
import re, ast, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt; from matplotlib.colors import TwoSlopeNorm
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "pdf.fonttype": 42})
A = pathlib.Path("/path/to/project/analyses/immune_prs"); OUT = pathlib.Path("/path/to/project/outputs/immune_prs"); FIG = pathlib.Path("/path/to/project/outputs/figures")
src = (A / "12_fig_panel.py").read_text()
def grab(name): return ast.literal_eval(re.search(rf"^{name} = (\{{.*?\}}|\[.*?\])$", src, re.M).group(1))
GLAB, TLAB, GORDER = grab("GLAB"), grab("TLAB"), grab("GORDER")
OUTC = [("1 drug resistance (L3+L4 vs L1+L2)", "Drug\nresistance"), ("4 L4 vs L3 (DR)", "Ongoing vs\nseizure-free\n(DR, chart)"),
        ("4c L4 vs L3, label-concordant only", "Same, label-\nconcordant\nonly"), ("2 Model B relapse hazard (DR)", "Relapse\nhazard\n(DR)"),
        ("3 fraction of follow-up ongoing (DR)", "Time with\nongoing\nseizures (DR)"), ("3 fraction of follow-up ongoing (all)", "Time with\nongoing\nseizures (all)")]
import sys; MODE = sys.argv[1] if len(sys.argv) > 1 else "base"   # "full": 29_full_covariates.csv (covset full) -> fig_two_hypotheses_v2_fullcov
if MODE == "full":
    F = pd.read_csv(OUT / "29_full_covariates.csv"); F = F[F.covset == "full"].copy()
    F["outcome"] = F.outcome.replace({"1 drug resistance": "1 drug resistance (L3+L4 vs L1+L2)", "4c L4 vs L3, label-concordant": "4c L4 vs L3, label-concordant only"})
    E = F[F.family == "H1"].copy(); I = F[F.family == "H2"].copy()
else:
    E = pd.read_csv(OUT / "09_associations_v2_epilepsy.csv"); I = pd.read_csv(OUT / "09_associations_v2.csv")
P = pd.read_csv(A / "panel.csv")
MLAB = {"ldpred2_auto": "LDpred2-auto", "prscs": "PRS-CS", "lassosum": "lassosum"}
ELAB = {"epilepsy_all": "All epilepsy", "epilepsy_focal": "Focal epilepsy", "epilepsy_GGE": "Generalized epilepsy (GGE)"}
rowsA = [("grp", ELAB[t])] + [] if False else []
for t in ["epilepsy_all", "epilepsy_focal", "epilepsy_GGE"]:
    rowsA.append(("grp", ELAB[t])); rowsA += [("row", f"{t}.{m}", "   " + MLAB[m]) for m in MLAB]
I = I[I.method == "ldpred2_auto"]; P["g"] = pd.Categorical(P.group, GORDER, ordered=True); P = P.sort_values(["g", "trait"])
rowsB, lastg = [], None
for t, g in zip(P.trait, P.group):
    if t not in set(I.trait): continue
    if g != lastg: rowsB.append(("grp", GLAB.get(g, g))); lastg = g
    rowsB.append(("row", f"{t}.ldpred2_auto", "   " + TLAB.get(t, t)))
def draw(ax, R, rows, title):
    n = len(rows); ax.set_xlim(-0.5, len(OUTC) - 0.5); ax.set_ylim(n - 0.5, -0.5); norm = TwoSlopeNorm(0, -4, 4); cm = plt.get_cmap("RdBu_r")
    for i, r in enumerate(rows):
        if r[0] == "grp":
            ax.text(-0.55, i, r[1], ha="right", va="center", weight="bold", fontsize=6.8); continue
        ax.text(-0.55, i, r[2].strip(), ha="right", va="center", fontsize=6.6)
        for j, (oc, _) in enumerate(OUTC):
            x = R[(R.score == r[1]) & (R.outcome == oc)]
            if x.empty or pd.isna(x.p.iloc[0]): ax.add_patch(plt.Rectangle((j - .48, i - .45), .96, .9, color="#f2f2f2", lw=0)); continue
            x = x.iloc[0]; s = np.sign(x.est) * min(-np.log10(max(x.p, 1e-12)), 4)
            ax.add_patch(plt.Rectangle((j - .48, i - .45), .96, .9, color=cm(norm(s)), lw=0))
            sig = (not bool(x.control)) and pd.notna(x.q_bh) and x.q_bh < .05
            if sig: ax.add_patch(plt.Rectangle((j - .48, i - .45), .96, .9, fill=False, ec="black", lw=1.4))
            ax.text(j, i, f"{x.effect:.2f}", ha="center", va="center", fontsize=6.2, weight="bold" if sig else "normal", color="white" if abs(s) > 2.6 else "black")
    ax.set_xticks(range(len(OUTC))); ax.set_xticklabels([o[1] for o in OUTC], fontsize=6.6); ax.xaxis.tick_top(); ax.tick_params(length=0)
    ax.set_yticks([]); [sp.set_visible(False) for sp in ax.spines.values()]; ax.axvline(2.5, color="black", lw=0.8)
    ax.text(1, -0.03, "cross-sectional (chart review)", transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.6, style="italic") if False else None
    return norm, cm
fig = plt.figure(figsize=(7.2, 9.6)); gs = fig.add_gridspec(2, 1, height_ratios=[len(rowsA) + 3.5, len(rowsB) + 3.5], hspace=0.27, left=0.36, right=0.985, top=0.905, bottom=0.07)
axA = fig.add_subplot(gs[0]); axB = fig.add_subplot(gs[1])
draw(axA, E, rowsA, "")
norm, cm = draw(axB, I, rowsB, "")
for ax, t in ((axA, "A  Hypothesis 1: polygenic risk for epilepsy (9 scores, 3 methods)"), (axB, "B  Hypothesis 2: immune and inflammatory polygenic scores (LDpred2-auto)")):
    bb = ax.get_position(); fig.text(0.01, bb.y1 + 0.066, t, ha="left", va="bottom", fontsize=8.5, weight="bold")
    ax.annotate("", xy=(0, 0), xycoords=ax.transAxes)
for ax in (axA, axB):
    for xc, lab in ((1, "Cross-sectional (chart review)"), (4, "Longitudinal (clinic notes)")):
        ax.annotate(lab, xy=(xc, 1.0), xycoords=ax.get_xaxis_transform(), xytext=(0, 30), textcoords="offset points", ha="center", va="bottom", fontsize=7, weight="bold", color="#555555")
        ax.annotate("", xy=(xc - 1.45, 1.0), xycoords=ax.get_xaxis_transform(), xytext=(0, 28), textcoords="offset points") 
cax = fig.add_axes([0.40, 0.035, 0.35, 0.012]); sm = plt.cm.ScalarMappable(norm=norm, cmap=cm); cb = fig.colorbar(sm, cax=cax, orientation="horizontal")
cb.set_ticks([-4, -2, 0, 2, 4]); cb.set_ticklabels(["≤1e-4", ".01", "1", ".01", "≤1e-4"]); cb.ax.tick_params(labelsize=6)
cb.set_label("P value (blue: lower risk; red: higher risk of the adverse outcome per SD)", fontsize=6.4)
fig.text(0.765, 0.03, "Cells: OR or HR per SD\nOutlined: BH q < .05\nGGE, height: controls", fontsize=6.2, va="bottom")
for ext in ("png", "pdf"): fig.savefig(FIG / (f"fig_two_hypotheses_v2.{ext}" if MODE == "base" else f"fig_two_hypotheses_v2_fullcov.{ext}"), dpi=300)
print("wrote", FIG / "fig_two_hypotheses_v2.png")
