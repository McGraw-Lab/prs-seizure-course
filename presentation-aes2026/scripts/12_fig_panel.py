"""Figure for the immune/inflammatory PRS panel (09 output).
Usage: python 12_fig_panel.py [09_associations.csv] Output: outputs/figures/fig_immune_panel_forest.{png,pdf}, fig_immune_panel_heat.{png,pdf}"""
import sys, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
A = pathlib.Path("/path/to/project/analyses/immune_prs"); FIG = pathlib.Path("/path/to/project/outputs/figures"); OUT = pathlib.Path("/path/to/project/outputs/immune_prs")
R = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else OUT / "09_associations.csv"); P = pd.read_csv(A / "panel.csv")
GORDER = ["autoimmune", "inflammation", "blood_cells", "innate_microglia", "allergic", "infection", "control_positive", "control_negative"]
GLAB = {"autoimmune": "Autoimmune", "inflammation": "Circulating inflammatory markers", "blood_cells": "Leukocyte counts", "innate_microglia": "Innate immunity / microglia", "allergic": "Allergic", "infection": "Infection", "control_positive": "Positive control", "control_negative": "Negative control"}
TLAB = {"multiple_sclerosis": "Multiple sclerosis (ImmunoChip 2013)", "multiple_sclerosis_gw": "Multiple sclerosis (GWAS 2011)", "rheumatoid_arthritis": "Rheumatoid arthritis", "SLE": "Systemic lupus", "type1_diabetes": "Type 1 diabetes", "IBD": "Inflammatory bowel disease", "crohns": "Crohn's disease", "ulcerative_colitis": "Ulcerative colitis", "celiac": "Coeliac disease", "psoriasis": "Psoriasis", "ankylosing_spondylitis": "Ankylosing spondylitis", "hypothyroidism": "Hypothyroidism", "CRP": "C-reactive protein", "IL6": "Interleukin-6", "IL18": "Interleukin-18", "TNF": "TNF-alpha", "neutrophil_count": "Neutrophil count", "lymphocyte_count": "Lymphocyte count", "monocyte_count": "Monocyte count", "eosinophil_count": "Eosinophil count", "alzheimers": "Alzheimer disease", "sTREM2_serum": "Soluble TREM2 (serum)", "asthma": "Asthma", "atopic_dermatitis": "Atopic dermatitis", "covid19_hospitalised": "COVID-19 hospitalisation", "GGE": "GGE (manuscript pipeline)", "height": "Height"}
P["g"] = pd.Categorical(P.group, GORDER, ordered=True); P = P.sort_values(["g", "trait"]); traits = [t for t in P.trait if t in set(R.trait)]
METH = [("ldpred2_auto", "LDpred2-auto", "#08306b"), ("prscs", "PRS-CS", "#2171b5"), ("lassosum", "lassosum", "#6baed6")]
OUTC = [("1 drug resistance (L3+L4 vs L1+L2)", "OR per SD", "1  Drug resistance\n(L3+L4 vs L1+L2, all)"), ("2 Model B relapse hazard (DR)", "HR per SD", "2  Relapse hazard\n(Model B, DR)"), ("3 fraction of follow-up ongoing (DR)", "OR per SD", "3  Fraction of follow-up\nongoing (DR)"), ("4 L4 vs L3 (DR)", "OR per SD", "4  Ongoing vs seizure-free\n(L4 vs L3, DR)")]
rows = []; last_g = None
for t in traits:
    g = P.set_index("trait").group[t]
    if g != last_g: rows.append(("__group__", g)); last_g = g
    rows.append(("trait", t))
n = len(rows); fig, axes = plt.subplots(1, len(OUTC), figsize=(11.5, 0.26 * n + 1.6), sharey=True, gridspec_kw=dict(left=0.24, right=0.99, top=0.9, bottom=0.07, wspace=0.12))
XL = (0.4, 2.5); XT = [0.5, 0.7, 1, 1.5, 2]
for j, (oc, xl, title) in enumerate(OUTC):
    ax = axes[j]; D = R[R.outcome == oc]
    for i, (kind, name) in enumerate(rows):
        y = n - 1 - i
        if kind == "__group__":
            if j == 0: ax.text(-0.02, y, GLAB[name], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7, weight="bold")
            ax.axhspan(y - 0.5, y + 0.5, color="#f3f3f3", lw=0, zorder=0); continue
        for k, (m, ml, col) in enumerate(METH):
            r = D[D.score == f"{name}.{m}"]
            if not len(r): continue
            r = r.iloc[0]; dy = 0.25 - 0.25 * k; lo, hi = max(r.lo, XL[0]), min(r.hi, XL[1]); sig = (not pd.isna(r.q_bh)) and r.q_bh < .05
            ax.plot([lo, hi], [y + dy, y + dy], color=col, lw=0.9); ax.plot(min(max(r.effect, XL[0]), XL[1]), y + dy, "o", mfc=col if sig else "white", mec=col, ms=3.2, mew=0.9)
            if r.hi > XL[1]: ax.annotate("", xy=(XL[1], y + dy), xytext=(XL[1] * 0.85, y + dy), arrowprops=dict(arrowstyle="->", color=col, lw=0.6))
            if r.lo < XL[0]: ax.annotate("", xy=(XL[0], y + dy), xytext=(XL[0] * 1.18, y + dy), arrowprops=dict(arrowstyle="->", color=col, lw=0.6))
        if j == 0: ax.text(-0.02, y, TLAB.get(name, name), transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.6)
    ax.set_xscale("log"); ax.set_xlim(*XL); ax.axvline(1, ls=":", color="#777", lw=0.7); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6, n - 0.4); ax.set_xticks(XT); ax.set_xticklabels([str(x) for x in XT]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_xlabel(xl); ax.set_title(title, loc="left", fontsize=8, weight="bold")
h = [plt.Line2D([], [], color=c, marker="o", mfc="white", ls="-", ms=3.2, label=l) for _, l, c in METH] + [plt.Line2D([], [], color="#444", marker="o", ls="", ms=3.2, label="filled: BH q < .05 (within outcome x method)")]
fig.legend(handles=h, loc="upper left", bbox_to_anchor=(0.24, 0.985), ncol=4, frameon=False, fontsize=7)
fig.suptitle("Immune / inflammatory PRS panel: pre-registered outcomes (per-SD effects, MHC-included scores)", x=0.24, ha="left", y=0.995, fontsize=9, weight="bold")
fig.savefig(FIG / "fig_immune_panel_forest.png", dpi=300); fig.savefig(FIG / "fig_immune_panel_forest.pdf"); print("forest written")
# ---- heat map: signed -log10 p, LDpred2 scores, MHC-included vs excluded -------------------------------------------------------
oc5 = [o for o, _, _ in OUTC] + ["3 fraction of follow-up ongoing (all)", "4c L4 vs L3, label-concordant only"]
fig, axes = plt.subplots(1, 2, figsize=(8.6, 0.24 * len(traits) + 1.4), sharey=True, gridspec_kw=dict(left=0.3, right=0.9, top=0.86, bottom=0.2, wspace=0.08))
for j, (suf, ttl) in enumerate([("ldpred2_auto", "LDpred2-auto, MHC included"), ("ldpred2_auto_noMHC", "LDpred2-auto, MHC excluded")]):
    M = np.full((len(traits), len(oc5)), np.nan)
    for a, t in enumerate(traits):
        for b, oc in enumerate(oc5):
            r = R[(R.score == f"{t}.{suf}") & (R.outcome == oc)]
            if len(r): M[a, b] = np.sign(r.iloc[0].est) * -np.log10(max(r.iloc[0].p, 1e-6))
    ax = axes[j]; im = ax.imshow(M, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto"); ax.set_xticks(range(len(oc5))); ax.set_xticklabels([("3 occupancy (DR)" if o.endswith("(DR)") and o.startswith("3") else "3 occupancy (all)" if o.startswith("3") else o.split(" (")[0].replace(", label-concordant only", "\nconcordant")) for o in oc5], rotation=40, ha="right", fontsize=6.5)
    ax.set_yticks(range(len(traits))); ax.set_yticklabels([TLAB.get(t, t) for t in traits], fontsize=6.5); ax.set_title(ttl, fontsize=8, loc="left", weight="bold")
    for a in range(len(traits)):
        for b in range(len(oc5)):
            if not np.isnan(M[a, b]) and abs(M[a, b]) > -np.log10(.05): ax.text(b, a, "*", ha="center", va="center", fontsize=7, color="black")
cb = fig.colorbar(im, ax=axes, fraction=0.025, pad=0.02); cb.set_label("signed -log10 p (positive = higher score, worse outcome)", fontsize=7)
fig.savefig(FIG / "fig_immune_panel_heat.png", dpi=300); fig.savefig(FIG / "fig_immune_panel_heat.pdf"); print("heat written")
