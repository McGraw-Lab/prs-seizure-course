"""Figure for the instrument check (23b)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; P = pd.read_csv(O + "23b_scatter.csv"); R = pd.read_csv(O + "23b_instrument.csv"); TC = {"T1": "#1a9850", "T2": "#fdae61", "T3": "#d73027"}
fig, (a, b) = plt.subplots(1, 2, figsize=(9.6, 3.9), gridspec_kw=dict(width_ratios=[1, 1.25], wspace=0.55, left=0.07, right=0.98, top=0.86, bottom=0.22))
a.scatter(P.z, P.anc_median, s=10 + 5 * np.sqrt(P.n_anc), c=[TC[t] for t in P.tert], alpha=0.6, lw=0); a.set_yscale("log"); a.set_yticks([1, 2, 3, 5, 8, 12]); a.set_yticklabels(["1", "2", "3", "5", "8", "12"]); a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
for t, g in P.groupby("tert"): m = np.exp(np.median(np.log(g.anc_median))); a.hlines(m, g.z.min(), g.z.max(), color=TC[t], lw=2.4); a.text(g.z.max() + 0.05, m, f"{m:.2f}", color=TC[t], va="center", fontsize=6.8)
a.set_xlabel("neutrophil-count PRS (SD, LDpred2-auto)"); a.set_ylabel("median outpatient ANC in notes (×10³/µL)"); a.set_title("A  Measured neutrophil counts rise with the PRS", loc="left", fontsize=8, weight="bold")
r = R[(R["values"] == "outpatient") & (R.adj == "sex+age+PC1-10") & (R.score.str.contains("ldpred2_auto$"))]; a.text(0.02, 0.03, f"n {int(r[(r.outcome == 'anc') & (r.score == 'neutrophil_count.ldpred2_auto')].n.iloc[0])} patients; +{r[(r.outcome == 'anc') & (r.score == 'neutrophil_count.ldpred2_auto')].pct.iloc[0]:.0f}% per SD (adjusted for sex, age, PC1–10)", transform=a.transAxes, fontsize=6.6, color="#333")
rows = [("neutrophil_count", "Neutrophil count PRS"), ("lymphocyte_count", "Lymphocyte count PRS"), ("monocyte_count", "Monocyte count PRS"), ("eosinophil_count", "Eosinophil count PRS"), ("height", "Height PRS (control)"), ("GGE", "GGE PRS (control)")]
M = [("ldpred2_auto", "#08306b"), ("prscs", "#2171b5"), ("lassosum", "#6baed6")]; ys = []
for j, (outc, lab, x0) in enumerate([("anc", "ANC", 0), ("alc", "ALC", 1)]):
    for i, (tr, tl) in enumerate(rows):
        y = len(rows) - 1 - i
        for k, (m, col) in enumerate(M):
            q = R[(R["values"] == "outpatient") & (R.adj == "sex+age+PC1-10") & (R.outcome == outc) & (R.score == f"{tr}.{m}")]
            if not len(q): continue
            q = q.iloc[0]; xx = j * 60 + q.pct; yy = y + 0.22 - 0.22 * k; b.plot([j * 60 + q.lo, j * 60 + q.hi], [yy, yy], color=col, lw=1); b.plot(xx, yy, "o", ms=3.4, color=col, mfc=col if q.p < .05 else "white")
    b.axvline(j * 60, color="#777", ls=":", lw=0.7); b.text(j * 60, len(rows) - 0.25, f"outpatient {lab}", ha="center", fontsize=7.5, weight="bold")
b.set_yticks(range(len(rows))); b.set_yticklabels([t for _, t in rows][::-1]); b.set_xticks([-20, 0, 20, 40, 60 - 20, 60, 80]); b.set_xticklabels(["−20", "0", "+20", "+40", "−20", "0", "+20"]); b.set_xlim(-25, 90); b.set_ylim(-0.6, len(rows) + 0.2)
b.set_xlabel("% change in the note-recorded count per SD of score", labelpad=2); b.set_title("B  Specificity: each count follows its own score", loc="left", fontsize=8, weight="bold")
h = [plt.Line2D([], [], color=c, marker="o", ls="-", ms=3.4, label=l) for (_, c), l in zip(M, ["LDpred2-auto", "PRS-CS", "lassosum"])] + [plt.Line2D([], [], color="#444", marker="o", mfc="white", ls="", ms=3.4, label="open: p ≥ .05")]
b.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=4, frameon=False, fontsize=6.6)
fig.suptitle("Instrument check: neutrophil-count PRS vs note-recorded blood counts (confounding not controlled)", x=0.07, ha="left", fontsize=8.8, weight="bold")
fig.savefig("/path/to/project/outputs/figures/fig_immune_neutrophil_instrument.png", dpi=300); fig.savefig("/path/to/project/outputs/figures/fig_immune_neutrophil_instrument.pdf"); print("written")
