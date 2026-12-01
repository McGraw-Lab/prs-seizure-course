"""31b (copy of 31 with panel E added, 2026-11-24)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; F = "/path/to/project/outputs/figures/"
P = pd.read_csv(O + "23b_scatter.csv"); R = pd.read_csv(O + "23b_instrument.csv"); RF = pd.read_csv(O + "30_robustness_forest.csv"); RF["label"] = RF.label.replace({"Excluding patients with an imputed relapse": "No imputed-date relapses"}); EM = pd.read_csv(O + "24_effect_modification.csv")
EM["modifier"] = EM.modifier.astype(str).str.replace("\n", " ").str.strip()
TC = {"T1": "#1a9850", "T2": "#fdae61", "T3": "#d73027"}; RED = "#b2182b"
fig = plt.figure(figsize=(7.4, 9.9)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.62, left=0.09, right=0.97, top=0.962, bottom=0.66)
gsb = fig.add_gridspec(1, 2, wspace=1.75, left=0.235, right=0.865, top=0.54, bottom=0.21)
# A
a = fig.add_subplot(gs[0]); a.scatter(P.z, P.anc_median, s=6 + 4 * np.sqrt(P.n_anc), c=[TC[t] for t in P.tert], alpha=0.6, lw=0); a.set_yscale("log")
a.set_yticks([1, 2, 3, 5, 8, 12]); a.set_yticklabels(["1", "2", "3", "5", "8", "12"]); a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
for t, g in P.groupby("tert"): m = np.exp(np.median(np.log(g.anc_median))); a.hlines(m, g.z.min(), g.z.max(), color=TC[t], lw=2.2); a.text(g.z.max() + 0.06, m, f"{m:.1f}", color=TC[t], va="center", fontsize=6.5, weight="bold")
r = R[(R["values"] == "outpatient") & (R.adj == "sex+age+PC1-10") & (R.outcome == "anc") & (R.score == "neutrophil_count.ldpred2_auto")].iloc[0]
a.text(0.03, 0.03, f"{int(r.n)} patients\n+{r.pct:.0f}% ANC per SD ({r.lo:.0f} to {r.hi:.0f}%), P = {r.p:.2f}".replace("P = 0.", "P = ."), transform=a.transAxes, fontsize=6.4, va="bottom")
a.set_xlabel("Neutrophil-count PRS, SD"); a.set_ylabel("Median outpatient ANC recorded in notes, ×10³/µL"); a.set_title("A  PRS and measured neutrophil count", loc="left", fontsize=8, weight="bold")
# B
b = fig.add_subplot(gs[1]); rows = [("neutrophil_count", "Neutrophil count"), ("lymphocyte_count", "Lymphocyte count"), ("monocyte_count", "Monocyte count"), ("eosinophil_count", "Eosinophil count"), ("height", "Height (control)"), ("GGE", "GGE (control)")]
M = [("ldpred2_auto", "#08306b"), ("prscs", "#2171b5"), ("lassosum", "#6baed6")]
for j, (outc, lab) in enumerate([("anc", "ANC"), ("alc", "ALC")]):
    for i, (tr, tl) in enumerate(rows):
        y = len(rows) - 1 - i
        for k, (m, col) in enumerate(M):
            q = R[(R["values"] == "outpatient") & (R.adj == "sex+age+PC1-10") & (R.outcome == outc) & (R.score == f"{tr}.{m}")]
            if not len(q): continue
            q = q.iloc[0]; yy = y + 0.22 - 0.22 * k; b.plot([j * 60 + q.lo, j * 60 + q.hi], [yy, yy], color=col, lw=0.9); b.plot(j * 60 + q.pct, yy, "o", ms=3, color=col, mfc=col if q.p < .05 else "white")
    b.axvline(j * 60, color="#777", ls=":", lw=0.7); b.text(j * 60, len(rows) - 0.3, lab, ha="center", fontsize=7, weight="bold")
b.set_yticks(range(len(rows))); b.set_yticklabels([t + " PRS" if "control" not in t else t for _, t in rows][::-1], fontsize=6.6); b.set_xticks([-20, 0, 20, 40, 60, 80]); b.set_xticklabels(["−20", "0", "+20", "−20", "0", "+20"]); b.set_xlim(-28, 88); b.set_ylim(-0.6, len(rows) + 0.15)
b.set_xlabel("% change in recorded count per SD of score"); b.set_title("B  Specificity of the first stage", loc="left", fontsize=8, weight="bold")
h = [plt.Line2D([], [], color=c, marker="o", ls="-", ms=3, label=l) for (_, c), l in zip(M, ["LDpred2-auto", "PRS-CS", "lassosum"])] + [plt.Line2D([], [], color="#444", marker="o", mfc="white", ls="", ms=3, label="open: P ≥ .05")]
b.legend(handles=h, loc="upper center", bbox_to_anchor=(0.4, -0.17), ncol=4, frameon=False, fontsize=6.2)
# forest helper
def forest(ax, items, title, xlab="HR per SD (95% CI)", xl=(0.8, 1.8)):
    n = len(items); ax.set_ylim(n - 0.5, -0.7); ax.set_xscale("log"); ax.set_xlim(*xl); ax.axvline(1, color="#777", ls=":", lw=0.7)
    ax.set_xticks([0.8, 1, 1.2, 1.5, 1.8]); ax.set_xticklabels(["0.8", "1", "1.2", "1.5", "1.8"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for i, it in enumerate(items):
        if it[0] == "hdr":
            ax.text(-0.02, i, it[1], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.8, weight="bold")
            if len(it) > 2: ax.text(1.04, i, it[2].replace("interaction ", "interaction\n"), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.2, color="#555")
            continue
        _, lab, hr, lo, hi, p = it; sig = p < .05
        ax.plot([lo, hi], [i, i], color=RED if sig else "#f4a582", lw=1.1); ax.plot(hr, i, "s", ms=3.6, color=RED if sig else "#f4a582", mfc=RED if sig else "white")
        ax.text(-0.02, i, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5)
        ax.text(1.04, i, f"{hr:.2f} ({lo:.2f}-{hi:.2f})", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.0)
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel(xlab); ax.set_title(title, loc="left", fontsize=8, weight="bold", x=-1.0)
# C
items = []
for sec in ["Primary", "Adjustment", "Seizure dates", "Score construction"]:
    items.append(("hdr", {"Primary": "Primary analysis", "Adjustment": "Adjustment", "Seizure dates": "Seizure dates", "Score construction": "Score construction"}[sec]))
    for _, r in RF[RF.section == sec].iterrows(): items.append(("row", r.label if sec != "Primary" else "Base covariates, corrected dates", r.hr, r.lo, r.hi, r.p))
c = fig.add_subplot(gsb[0]); forest(c, items, "C  Robustness: relapse hazard, drug-resistant")
# D
def g(mod): x = EM[(EM.outcome == "Model B relapse HR") & (EM.modifier == mod)]; return x.iloc[0] if len(x) else None
def ip(mod): x = g(mod); return f"interaction P = {x.p:.2f}".replace("= 0.", "= .") if x is not None else ""
SUB = [("Drug resistance", "INTERACTION score x DR", [("Drug-resistant", "drug-resistant"), ("Not drug-resistant", "not drug-resistant")]),
       ("MRI (DR)", "INTERACTION DR: score x lesional", [("Lesional", "DR: lesional (HS or other lesion)"), ("Nonlesional", "DR: non-lesional (normal or nonspecific MRI)")]),
       ("Resection (DR)", "INTERACTION DR: score x ever resected", [("Ever resected", "DR: ever resected"), ("Never resected", "DR: never resected")]),
       ("Sex (DR)", "INTERACTION DR: score x female", [("Female", "DR: female"), ("Male", "DR: male")]),
       ("Onset age (DR)", "INTERACTION DR: score x onset<18", [("< 18 y", "DR: onset < 18"), ("≥ 18 y", "DR: onset >= 18")])]
items = []
for hdr, im, subs in SUB:
    items.append(("hdr", hdr, ip(im)))
    for lab, mod in subs:
        x = g(mod)
        if x is not None: items.append(("row", f"{lab} (n {int(x.n)})", x.est, x.lo, x.hi, x.p))
d = fig.add_subplot(gsb[1]); forest(d, items, "D  Subgroups: relapse hazard", xl=(0.7, 2.2)); d.set_xticks([0.7, 1, 1.5, 2.2]); d.set_xticklabels(["0.7", "1", "1.5", "2.2"])
# E
PS = pd.read_csv(O + "37_estimates.csv"); gse = fig.add_gridspec(1, 2, wspace=1.75, left=0.235, right=0.865, top=0.125, bottom=0.055)
def pe(o, a): x = PS[(PS.outcome == o) & (PS.analysis == a)].iloc[0]; return x
for k, (o, lab, xl, tk, xlab) in enumerate([("relapse", "Relapse hazard", (0.8, 1.8), [0.8, 1, 1.2, 1.5, 1.8], "HR per SD (95% CI)"), ("occupancy", "Time with ongoing seizures", (0.8, 3.0), [1, 1.5, 2, 3], "OR per SD (95% CI)")]):
    e = fig.add_subplot(gse[k]); e.set_xscale("log"); e.set_xlim(*xl); e.set_ylim(1.6, -0.9); e.axvline(1, color="#777", ls=":", lw=0.7); e.set_xticks(tk); e.set_xticklabels([str(t) for t in tk]); e.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for i, (rl, an) in enumerate([("Primary model", "paper model in these patients (base covariates)"), ("Balanced on 17 covariates", "ebal weights, FULL: weighted, exposure only [PRIMARY]")]):
        x = pe(o, an); e.plot([x.lo, x.hi], [i, i], color=RED, lw=1.1); e.plot(x.est, i, "s", ms=3.6, color=RED, mfc=RED if x.p < .05 else "white")
        e.text(-0.02, i, rl, transform=e.get_yaxis_transform(), ha="right", va="center", fontsize=6.5); e.text(1.04, i, f"{x.est:.2f} ({x.lo:.2f}-{x.hi:.2f})", transform=e.get_yaxis_transform(), ha="left", va="center", fontsize=6.0)
    e.text(-0.02, -0.75, lab, transform=e.get_yaxis_transform(), ha="right", va="center", fontsize=6.8, weight="bold"); e.set_yticks([]); e.spines["left"].set_visible(False); e.set_xlabel(xlab)
    if k == 0: e.set_title("E  Covariate balancing, drug-resistant", loc="left", fontsize=8, weight="bold", x=-1.0)
fig.text(0.5, 0.008, "Filled markers: P < .05. Estimates per SD of the neutrophil-count PRS; relapse hazard ratios from the recurrent-event Cox model (cluster-robust 95% CI).", ha="center", fontsize=6.3, color="#444")
for ext in ("png", "pdf"): fig.savefig(F + f"fig4_neutrophil_validation_robustness_v2.{ext}", dpi=300)
print("wrote", F + "fig4_neutrophil_validation_robustness_v2.png")
