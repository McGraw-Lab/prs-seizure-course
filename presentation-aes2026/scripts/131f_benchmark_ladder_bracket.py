"""70b (kept) with the two relapse rows of this study replaced by the bracket (131b)."""
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, shutil
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10.5, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})
d = np.abs(np.random.default_rng(1).normal(0, np.sqrt(2), 1000000)); C = lambda r: float(np.mean(1 / (1 + np.exp(-np.log(r) * d))))
PRS, EPI, NEU, OTH, INK, GREY = "#6A3D9A", "#B2182B", "#2166AC", "#B35806", "#222B38", "#9AA3AF"
# (label, value, lo, hi, kind) kind: o observed, i implied from effect per SD, c includes a large-effect locus or clinical covariates
import pandas as pd
_c = pd.read_csv("/path/to/project/outputs/immune_prs/70_cindex.csv"); _g = lambda c: (lambda r: (float(r.est), float(r.lo), float(r.hi)))(_c[(_c.cell == c) & (_c.quantity == "prs_alone")].iloc[0])
_bc = pd.read_csv("/path/to/project/outputs/immune_prs/131b_cindex.csv"); _b = lambda rg, st: (lambda r: (float(r.est), float(r.lo), float(r.hi)))(_bc[(_bc.regime == rg) & (_bc.set == st)].iloc[0])
G = [("This study: neutrophil-count PRS alone", PRS, [
        ("Relapse, low end (monthly+ intervals censored), drug-resistant", *_b("L", "drug-resistant"), "o"), ("Relapse, low end, all patients", *_b("L", "all patients"), "o"),
        ("Seizure rate, high end (imputed diary), drug-resistant", *_b("H", "drug-resistant"), "o"), ("Seizure rate, high end, all patients", *_b("H", "all patients"), "o"),
        ("Time with ongoing seizures, drug-resistant patients", *_g("time with ongoing seizures, drug-resistant"), "o"), ("Time with ongoing seizures, all patients", *_g("time with ongoing seizures, all patients"), "o")]),
     ("Epilepsy (occurrence)", EPI, [
        ("Focal epilepsy PRS (HR 1.13; Heyne 2024)", C(1.13), None, None, "i"),
        ("Generalized epilepsy PRS, after a first unspecified seizure (Heyne 2024)", 0.60, 0.53, 0.67, "o"),
        ("Generalized epilepsy PRS, lifetime (Heyne 2024)", 0.64, 0.61, 0.68, "o")]),
     ("Other neurologic disease", NEU, [
        ("Ischaemic stroke PRS (HR 1.26; Abraham 2019)", C(1.26), None, None, "i"),
        ("Parkinson disease PRS, early vs late onset among patients (Koch 2021)", 0.590, 0.551, 0.629, "o"),
        ("Parkinson disease PRS, occurrence (Koch 2021)", 0.645, 0.630, 0.660, "o"),
        ("Parkinson disease PRS, occurrence (Nalls 2019, test set)", 0.692, 0.660, 0.725, "o"),
        ("Multiple sclerosis PRS with HLA (Shams 2023, UK Biobank)", 0.73, 0.72, 0.74, "c"),
        ("Alzheimer disease: APOE + PRS + age + sex (Escott-Price 2015)", 0.782, 0.77, 0.80, "c")]),
     ("Other fields", OTH, [
        ("Coronary disease PRS (Elliott 2020)", 0.61, 0.60, 0.62, "o"),
        ("Breast cancer PRS (Mavaddat 2019)", 0.630, 0.628, 0.651, "o"),
        ("Coronary disease, clinical risk equations (Elliott 2020)", 0.76, 0.75, 0.77, "c"),
        ("Coronary disease, clinical risk equations + PRS (Elliott 2020)", 0.78, 0.77, 0.79, "c"),
        ("Type 1 diabetes genetic risk score with HLA (Sharp 2019)", 0.92, None, None, "c")])]
n = sum(len(g[2]) for g in G) + len(G); fig, ax = plt.subplots(figsize=(9.2, 6.9), dpi=220); y = n
for head, col, rows in G:
    ax.text(0.488, y, head, fontweight="bold", color=col, va="center", ha="right", fontsize=10.5); y -= 1
    for lab, v, lo, hi, k in rows:
        if lo is not None: ax.plot([lo, hi], [y, y], color=col, lw=1.6)
        ax.plot([v], [y], {"o": "o", "i": "o", "c": "s"}[k], mfc="white" if k == "i" else col, mec=col, mew=1.6, ms=7.5, zorder=5)
        ax.text(0.488, y, lab, va="center", ha="right", fontsize=9.6, color=INK); ax.text(max(v, hi or v) + 0.012, y, "%.2f" % v, va="center", fontsize=9.6, color=INK); y -= 1
ax.axvline(0.5, color=GREY, ls=":", lw=1); ax.axvline(0.70, color=GREY, ls="--", lw=1); ax.text(0.70, n + 0.9, "0.70", color="#5B6675", ha="center", fontsize=9.5); ax.text(0.5, n + 0.9, "chance", color="#5B6675", ha="center", fontsize=9.5)
ax.set_xlim(0.49, 0.97); ax.set_ylim(0.3, n + 0.6); ax.set_yticks([]); ax.set_xticks([0.5, 0.6, 0.7, 0.8, 0.9]); ax.set_xlabel("C index or AUC")
h = [plt.Line2D([], [], marker="o", ls="", mfc="white", mec=INK, mew=1.6, ms=7, label="Implied by effect per SD"), plt.Line2D([], [], marker="o", ls="", color=INK, ms=7, label="Observed, PRS (95% CI)"), plt.Line2D([], [], marker="s", ls="", color=INK, ms=7, label="Observed, with a major locus\nor clinical predictors")]
ax.legend(handles=h, frameon=False, fontsize=9, loc="upper right", bbox_to_anchor=(1.0, 0.99)); fig.subplots_adjust(left=0.50, right=0.98, top=0.95, bottom=0.09)
F = "/path/to/project/outputs/figures/fig_131_benchmark_ladder_bracket.png"; fig.savefig(F); shutil.copy(F, "/path/to/scratch/v32/f_bench_ladder_bracket.png"); print([round(C(x), 3) for x in (1.13, 1.19, 1.26, 1.53)])
