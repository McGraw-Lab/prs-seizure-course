"""Forest plots and small diagrams for talk deck v3."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Circle, Rectangle
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
T = "/path/to/scratch/slides_v2/"; O = "/path/to/project/outputs/immune_prs/"; M = "/path/to/project/manuscripts/neutrophil_prs_jama_neurology/"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False, "axes.spines.left": False})
SF, ON, GREY, NAVY, PRS, DRC = "#2166AC", "#B2182B", "#9AA3AF", "#1B2A41", "#6A3D9A", "#B35806"
def pfmt(p):
    if p is None or (isinstance(p, float) and np.isnan(p)): return ""
    return "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}")).replace("0.", ".")
def forest(panels, rows, fn, figsize, xlim=(0.6, 2.6), ticks=(0.75, 1, 1.5, 2), fs=9.5, lab_w=0.3, note=None, colors=None, tf=0.5, top=0.9):
    """rows: list of dicts {label, head(bool)} ; panels: list of dicts {title, xlabel, vals: {row_index: (est, lo, hi, p, extra)}}"""
    n = len(rows); fig = plt.figure(figsize=figsize); npan = len(panels); pw = (1 - lab_w - 0.01) / npan; bot = 0.11 if note is None else 0.15
    axl = fig.add_axes([0, bot, lab_w, top - bot]); axl.set_ylim(n - 0.5, -0.5); axl.set_xlim(0, 1); axl.axis("off")
    for i, r in enumerate(rows): axl.text(0.02 if r.get("head") else 0.07, i, r["label"], va="center", ha="left", fontsize=fs, fontweight="bold" if r.get("head") else "normal", color=NAVY if r.get("head") else "black")
    for k, P in enumerate(panels):
        ax = fig.add_axes([lab_w + k * pw, bot, pw * (1 - tf), top - bot]); ax.set_ylim(n - 0.5, -0.5); ax.set_xscale("log"); xl = P.get("xlim", xlim); ax.set_xlim(*xl); ax.axvline(1, color="black", lw=0.8, ls=":"); tk = P.get("ticks", ticks); ax.set_xticks(list(tk)); ax.set_xticklabels([str(t) for t in tk], fontsize=fs - 1); ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.set_yticks([]); ax.set_xlabel(P["xlabel"], fontsize=fs - 0.5)
        ax.set_title(P["title"], fontsize=fs + 0.5, fontweight="bold", loc="left", pad=6); col = P.get("color", NAVY)
        at = fig.add_axes([lab_w + k * pw + pw * (1 - tf), bot, pw * tf, top - bot]); at.set_ylim(n - 0.5, -0.5); at.set_xlim(0, 1); at.axis("off")
        for i, v in P["vals"].items():
            est, lo, hi, p = v[:4]; extra = v[4] if len(v) > 4 else None; sig = (p is not None and not np.isnan(p) and p < .05) if p is not None else (lo > 1 or hi < 1); sig = P["sig"].get(i, False) if "sig" in P else sig; c = (colors or {}).get(i, col)
            ax.plot([max(lo, xl[0]), min(hi, xl[1])], [i, i], color=c, lw=1.6); ax.plot([min(max(est, xl[0]), xl[1])], [i], marker="s", ms=6.5, mfc=c if sig else "white", mec=c, mew=1.5, ls="none")
            at.text(0.03, i, f"{est:.2f} ({lo:.2f}-{hi:.2f})" + ((" " + extra) if extra is not None else ("  " + pfmt(p) if p is not None else "")), va="center", ha="left", fontsize=fs - 0.5, fontweight="bold" if sig else "normal")
    if note: fig.text(0.01, 0.015, note, fontsize=fs - 1, color="#5B6675", ha="left", va="bottom")
    fig.savefig(T + fn, dpi=220); plt.close(fig)
# ------------------------------------------------------------ H1: epilepsy PRS (LDpred2-auto), six outcomes
e = pd.read_csv(O + "09_associations_v2_epilepsy.csv"); OUTC = [("1 drug resistance (L3+L4 vs L1+L2)", "Drug resistance (OR)"), ("4 L4 vs L3 (DR)", "Ongoing vs seizure-free (chart), DR (OR)"), ("4c L4 vs L3, label-concordant only", "Same, chart label agrees with notes (OR)"), ("2 Model B relapse hazard (DR)", "Relapse hazard, DR (HR)"), ("3 fraction of follow-up ongoing (DR)", "Time with ongoing seizures, DR (OR)"), ("3 fraction of follow-up ongoing (all)", "Time with ongoing seizures, all (OR)")]
rows = []; vals = {}
for sc, nm in [("epilepsy_GGE", "Generalized epilepsy (GGE) PRS"), ("epilepsy_all", "All-epilepsy PRS"), ("epilepsy_focal", "Focal epilepsy PRS")]:
    rows.append(dict(label=nm, head=True))
    for oc, ol in OUTC:
        r = e[(e.score == sc + ".ldpred2_auto") & (e.outcome == oc)].iloc[0]; vals[len(rows)] = (r.effect, r.lo, r.hi, r.p, pfmt(r.p) + ("; q = " + f"{r.q_bh:.2f}".replace("0.", ".") if r.q_bh < .05 else "")); rows.append(dict(label=ol))
forest([dict(title="Estimate per SD of PRS (95% CI), LDpred2-auto", xlabel="OR or HR per SD", vals=vals, xlim=(0.4, 1.6), ticks=(0.5, 0.75, 1, 1.5))], rows, "f_h1.png", (7.0, 5.6), lab_w=0.44, fs=9.5, tf=0.6)
# ------------------------------------------------------------ H2: neutrophil-count PRS, five outcomes x three methods
a = pd.read_csv(O + "09_associations_v2.csv"); a = a[a.trait == "neutrophil_count"]; rows = []; vals = {}
for oc, ol in [OUTC[4], OUTC[5], OUTC[3], OUTC[0], OUTC[1]]:
    rows.append(dict(label=ol, head=True))
    for m, ml in [("ldpred2_auto", "LDpred2-auto"), ("prscs", "PRS-CS"), ("lassosum", "lassosum")]:
        r = a[(a.method == m) & (a.outcome == oc)].iloc[0]; vals[len(rows)] = (r.effect, r.lo, r.hi, r.p, pfmt(r.p) + ("; q = " + (f"{r.q_bh:.3f}" if r.q_bh < .01 else f"{r.q_bh:.2f}").replace("0.", ".") if (m == "ldpred2_auto" and r.q_bh < .05) else "")); rows.append(dict(label=ml))
forest([dict(title="Neutrophil-count PRS, per SD (95% CI)", xlabel="OR or HR per SD", vals=vals, xlim=(0.6, 2.2), ticks=(0.75, 1, 1.5, 2), color=ON)], rows, "f_h2.png", (7.0, 5.6), lab_w=0.44, fs=9.5, tf=0.6)
# ------------------------------------------------------------ relapse: dose-response with a common reference; forest
q = pd.read_csv(O + "19v2_quintiles.csv"); sp = pd.read_csv(O + "51_spline_refQ1.csv"); fig, ax = plt.subplots(figsize=(4.3, 3.3)); ax.spines["left"].set_visible(True)
ax.fill_between(sp.z, np.exp(sp.loghr - 1.96 * sp.se), np.exp(sp.loghr + 1.96 * sp.se), color="#C6DBEF"); ax.plot(sp.z, np.exp(sp.loghr), color=SF, lw=2, label="Penalised spline (df 3)")
ax.errorbar(q.z_mean[1:], q.hr[1:], yerr=[q.hr[1:] - q.lo[1:], q.hi[1:] - q.hr[1:]], fmt="o", color=NAVY, ms=6, capsize=3, label="Quintile vs lowest quintile"); ax.plot(q.z_mean[0], 1, "o", mfc="white", mec=NAVY, ms=6); ax.axhline(1, color="black", lw=0.8, ls=":")
ax.set_yscale("log"); ax.set_yticks([0.7, 1, 1.5, 2, 3]); ax.set_yticklabels(["0.7", "1", "1.5", "2", "3"]); ax.yaxis.set_minor_locator(matplotlib.ticker.NullLocator()); ax.set_ylim(0.6, 3.2); ax.set_xlim(-2.5, 2.5); ax.set_xlabel("Neutrophil-count PRS, SD"); ax.set_ylabel("Relapse hazard ratio vs lowest quintile"); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Dose-response (both relative to the lowest quintile)", fontsize=10, fontweight="bold", loc="left"); fig.tight_layout(); fig.savefig(T + "f_dose.png", dpi=220); plt.close(fig)
rb = pd.read_csv(O + "30_robustness_forest.csv"); g = lambda lab: rb[rb.label == lab].iloc[0]; rows = [dict(label="Per SD of PRS", head=True)]; vals = {}
for lab, nm in [("Primary model (corrected dates)", "LDpred2-auto (primary)"), ("PRS-CS", "PRS-CS"), ("lassosum", "lassosum")]: r = g(lab); vals[len(rows)] = (r.hr, r.lo, r.hi, r.p); rows.append(dict(label=nm))
rows.append(dict(label="Quintile vs lowest quintile", head=True))
for k in range(1, 5): vals[len(rows)] = (q.hr[k], q.lo[k], q.hi[k], q.p[k]); rows.append(dict(label=f"Quintile {k + 1}"))
forest([dict(title="Relapse hazard ratio (95% CI)", xlabel="HR", vals=vals, xlim=(0.8, 2.6), ticks=(1, 1.5, 2), color=ON)], rows, "f_relapse.png", (4.6, 3.0), lab_w=0.36, fs=9)
Image.open(M + "figures/fig3.png").crop((0, 90, 1510, 780)).save(T + "c_fig3AB.png")
# ------------------------------------------------------------ two-state model
f20 = pd.read_csv(O + "20_forest.csv"); f20 = f20[f20.method == "ldpred2_auto"]; TM = {"relapse S->O": 0, "remission O->S": 1, "stationary odds of ongoing": 2}
def m20(key): d = f20[f20.model.str.contains(key)]; return {TM[t]: (r.hr, r.lo, r.hi, (2 * (1 - __import__("scipy.stats").stats.norm.cdf(abs(r.est / r.se))))) for t, r in zip(d.term, d.itertuples())}
rowsA = [dict(label="All patients (n = 207), one model", head=True), dict(label="Neutrophil-count PRS, per SD"), dict(label="Drug resistance"), dict(label="Drug-resistant patients only (n = 122)", head=True), dict(label="Neutrophil-count PRS, per SD"), dict(label="Model variants, all patients, PRS per SD", head=True), dict(label="Patient-level random intercept"), dict(label="Hidden Markov, misclassified states")]
from scipy.stats import norm
def pv(est, lo, hi): se = (np.log(hi) - np.log(lo)) / 3.92; return 2 * (1 - norm.cdf(abs(np.log(est) / se)))
ALLP = [(1.39, 1.08, 1.78), (0.87, 0.69, 1.09), (1.60, 1.30, 1.97)]; ALLD = [(1.60, 0.90, 2.83), (0.29, 0.18, 0.48), (5.45, 3.53, 8.42)]; dr_ = m20("DR only"); mx = m20("mixed"); hm = m20("HMM"); pans = []
for j, (tt, xl_, lim, tk) in enumerate([("Relapse rate ratio", "seizure-free to ongoing", (0.5, 4), (0.5, 1, 2, 4)), ("Remission rate ratio", "ongoing to seizure-free", (0.15, 2.2), (0.25, 0.5, 1, 2)), ("Long-run odds of ongoing seizures", "odds ratio", (0.8, 9), (1, 2, 4, 8))]):
    v = {1: ALLP[j] + (pv(*ALLP[j]),), 2: ALLD[j] + (pv(*ALLD[j]),), 4: dr_[j][:3] + (pv(*dr_[j][:3]),), 6: mx[j][:3] + (pv(*mx[j][:3]),), 7: hm[j][:3] + (pv(*hm[j][:3]),)}; pans.append(dict(title=tt, xlabel=xl_, vals=v, xlim=lim, ticks=tk))
forest(pans, rowsA, "f_twostate.png", (12.3, 3.5), lab_w=0.25, fs=9.5, tf=0.58, colors={1: PRS, 2: DRC, 4: PRS, 6: PRS, 7: PRS})
Image.open(M + "supplement/figures/efig7_prs_dr_transitions.png").crop((0, 110, 2160, 790)).save(T + "c_efig7A.png")
# ------------------------------------------------------------ balancing
m = pd.read_csv(O + "37_estimates.csv"); AN = [("paper model in these patients (base covariates)", "Primary model, same patients"), ("regression adjustment, FULL set, no weights", "Regression adjustment, 17 covariates"), ("ebal weights, FULL: weighted, exposure only [PRIMARY]", "Entropy balancing, 17 covariates"), ("ebal weights, FULL: doubly robust (weights + covariates)", "Entropy balancing + covariates in outcome model"), ("cbps weights, FULL: weighted, exposure only", "CBPS weights (bootstrap 95% CI)"), ("ebal weights, REDUCED: weighted, exposure only", "Entropy balancing, 10 selected covariates"), ("ebal weights, FULL + follow-up covariates: weighted, exposure only", "Entropy balancing, + follow-up, visits, surgery")]
rows = [dict(label=l, head=(k == 2)) for k, (_, l) in enumerate(AN)]; pans = []
for oc, tt, xl_, lim, tk in [("relapse", "Relapse hazard, HR (100 patients, 412 relapses)", "HR per SD", (0.9, 1.7), (1, 1.25, 1.5)), ("occupancy", "Time with ongoing seizures, OR (115 patients)", "OR per SD", (0.9, 3.2), (1, 1.5, 2, 3))]:
    v = {}
    for k, (key, _) in enumerate(AN):
        r = m[(m.outcome == oc) & (m.analysis == key)].iloc[0]; lo, hi = (r.boot_lo, r.boot_hi) if key.startswith("cbps") else (r.lo, r.hi); v[k] = (r.est, lo, hi, r.p)
    pans.append(dict(title=tt, xlabel=xl_, vals=v, xlim=lim, ticks=tk, color=ON))
forest(pans, rows, "f_balance.png", (12.3, 3.3), lab_w=0.3, fs=9.5, tf=0.55)
# ------------------------------------------------------------ robustness and subgroups, both outcomes (drug-resistant patients)
oc_ = pd.read_csv(O + "51_robustness_occupancy.csv"); em = pd.read_csv(O + "24_effect_modification.csv"); B = em[em.outcome == "Model B relapse HR"]; F = em[em.outcome == "fraction of follow-up ongoing"]
def gb(d, lab): r = d[d.modifier == lab]; return None if not len(r) else (float(r.est.iloc[0]), float(r.lo.iloc[0]), float(r.hi.iloc[0]), float(r.p.iloc[0]))
rows = []; vb = {}; vo = {}
def addrow(lab, b=None, o=None, head=False):
    if b is not None: vb[len(rows)] = b
    if o is not None: vo[len(rows)] = o
    rows.append(dict(label=lab, head=head))
rr = lambda lab: (lambda r: (r.hr, r.lo, r.hi, r.p))(rb[rb.label == lab].iloc[0]); ro = lambda lab: (lambda r: (r["or"], r.lo, r.hi, r.p))(oc_[oc_.label == lab].iloc[0])
addrow("Primary model", rr("Primary model (corrected dates)"), ro("Primary model")); addrow("Adjustment", head=True)
for l30, l51, lab in [("+ sex", "+ sex", "+ sex"), ("+ PCs 3-10", "+ PCs 3-10", "+ PCs 3-10"), ("+ onset age, MRI, EEG", "+ onset age, MRI, EEG", "+ onset age, MRI, EEG"), ("+ ASM count and class", "+ ASM count and class", "+ ASM count and class")]: addrow(lab, rr(l30), ro(l51))
addrow("Seizure dates (relapse model only)", head=True); addrow("Uncorrected dates", rr("Original dates (uncorrected)")); addrow("Seizures dated to the day only", rr("Exactly dated seizures only"))
addrow("Score construction", head=True)
for l, lab in [("PRS-CS", "PRS-CS"), ("lassosum", "lassosum"), ("LDpred2-auto, MHC excluded", "LDpred2-auto, MHC excluded")]: addrow(lab, rr(l), ro(l))
addrow("Subgroups", head=True)
SG = [("Drug-resistant", "drug-resistant", "drug-resistant"), ("Not drug-resistant", "not drug-resistant", "not drug-resistant"), ("Lesional MRI", "DR: lesional (HS or other lesion)", "DR: lesional = 1"), ("Nonlesional MRI", "DR: non-lesional (normal or nonspecific MRI)", "DR: lesional = 0"), ("Ever resected", "DR: ever resected", "DR: resected = 1"), ("Never resected", "DR: never resected", "DR: resected = 0"), ("Female", "DR: female", "DR: female = 1"), ("Male", "DR: male", "DR: female = 0"), ("Onset before 18 y", "DR: onset < 18", "DR: onset_young = 1"), ("Onset at 18 y or later", "DR: onset >= 18", "DR: onset_young = 0")]
INT = {"Not drug-resistant": ("INTERACTION score x DR", "INTERACTION score x DR"), "Nonlesional MRI": ("INTERACTION DR: score x lesional", "INTERACTION DR: score x lesional"), "Never resected": ("INTERACTION DR: score x ever resected", "INTERACTION DR: score x resected"), "Male": ("INTERACTION DR: score x female", "INTERACTION DR: score x female"), "Onset at 18 y or later": ("INTERACTION DR: score x onset<18", "INTERACTION DR: score x onset_young")}
for lab, kb, ko in SG:
    b = gb(B, kb); o = gb(F, ko)
    if lab in INT: pb = gb(B, INT[lab][0])[3]; po = gb(F, INT[lab][1])[3]; b = b[:3] + (b[3], "int. " + pfmt(pb)); o = o[:3] + (o[3], "int. " + pfmt(po))
    else: b = b[:3] + (b[3], ""); o = o[:3] + (o[3], "")
    addrow(lab, b, o)
forest([dict(title="Relapse hazard, HR per SD (recurrent-event Cox)", xlabel="HR per SD", vals=vb, xlim=(0.8, 1.7), ticks=(1, 1.25, 1.5), color=ON), dict(title="Time with ongoing seizures, OR per SD (two-state model)", xlabel="OR per SD", vals=vo, xlim=(0.7, 3.4), ticks=(1, 1.5, 2, 3), color=PRS)], rows, "f_robust.png", (12.3, 5.5), lab_w=0.2, fs=9, tf=0.52)
# ------------------------------------------------------------ Mendelian randomisation
mr = pd.read_csv(O + "18_mr.csv"); rows = [dict(label="Higher neutrophil count → epilepsy risk", head=True)]; vals = {}
for key, lab in [("neutrophil -> epilepsy_all", "All epilepsy (257 instruments)"), ("neutrophil -> epilepsy_focal", "Focal epilepsy (255 instruments)"), ("neutrophil -> GGE", "Generalized epilepsy (253 instruments)")]: r = mr[mr.analysis.str.strip() == key].iloc[0]; vals[len(rows)] = (r.ivw_or, r.ivw_lo, r.ivw_hi, r.ivw_p); rows.append(dict(label=lab))
rows.append(dict(label="Epilepsy liability → neutrophil count", head=True)); r = mr[mr.analysis.str.startswith("REVERSE GGE")].iloc[0]; vals[len(rows)] = (r.ivw_or, r.ivw_lo, r.ivw_hi, r.ivw_p); rows.append(dict(label="Generalized epilepsy (20 instruments)"))
rows.append(dict(label="Relapse hazard per SD of PRS (45 patients)", head=True)); vals[len(rows)] = (1.14, 0.87, 1.48, pv(1.14, 0.87, 1.48)); rows.append(dict(label="Without adjustment for the measured count")); vals[len(rows)] = (1.15, 0.86, 1.53, pv(1.15, 0.86, 1.53)); rows.append(dict(label="Adjusted for the measured count")); vals[len(rows)] = (0.99, 0.72, 1.21, pv(0.99, 0.72, 1.21)); rows.append(dict(label="Measured count itself (per SD of log count)"))
forest([dict(title="Estimate (95% CI)", xlabel="OR or HR", vals=vals, xlim=(0.7, 1.6), ticks=(0.75, 1, 1.25, 1.5))], rows, "f_mr.png", (6.3, 3.9), lab_w=0.5, fs=10.5, tf=0.62)
Image.open(M + "figures/fig4.png").crop((64, 40, 2220, 1260)).save(T + "c_fig4AB.png")
# ------------------------------------------------------------ partition, four cells (script 50)
d = pd.read_csv(O + "50_partition_symmetric.csv"); PR = [("Full score", None, None), ("Neutrophil-biology gene sets", None, "h"), ("Union of 9 categories (523 genes)", ("gene sets", "Union_curated_categories"), None), ("Neutrophil-count GWAS loci", None, "h"), ("Within 500 kb of a significant variant", ("GWAS loci", "Genome-wide-significant loci"), None), ("Sub-threshold remainder", ("GWAS loci", "Sub-threshold remainder"), None),
      ("Chromatin accessibility", None, "h"), ("Open in progenitors only", ("chromatin", "Prog_only"), None), ("Open in neutrophils only", ("chromatin", "Neut_only"), None), ("Open in both", ("chromatin", "Both_prog_and_neut"), None), ("Open in neither", ("chromatin", "Neither"), None),
      ("Predicted effect (AlphaGenome)", None, "h"), ("Progenitors only", ("AlphaGenome", "Prog_only"), None), ("Neutrophils only", ("AlphaGenome", "Neut_only"), None), ("Both", ("AlphaGenome", "Both"), None), ("Neither", ("AlphaGenome", "Neither"), None)]
PR[0] = ("Full score", ("full", "Full score (MHC included)"), None); rows = [dict(label=l, head=(h == "h" or l == "Full score")) for l, _, h in PR]; pans = []
for cl, tt, xl_, lim, tk in [("B_DR", "Relapse hazard, HR\n\ndrug-resistant (n = 106)", "HR", (0.8, 1.6), (1, 1.25, 1.5)), ("B_ALL", "Relapse hazard, HR\n\nall patients (n = 181)", "HR", (0.8, 1.6), (1, 1.25, 1.5)), ("O_DR", "Time with ongoing\nseizures, OR\ndrug-resistant (n = 122)", "OR", (0.7, 2.3), (1, 1.5, 2)), ("O_ALL", "Time with ongoing\nseizures, OR\nall patients (n = 207)", "OR", (0.7, 2.3), (1, 1.5, 2))]:
    v = {}
    for k, (_, key, _) in enumerate(PR):
        if key is None: continue
        r = d[(d.family == key[0]) & (d.set == key[1]) & (d.cell == cl)].iloc[0]; v[k] = (r.est, r.lo, r.hi, r.p, ("†" if (pd.notna(r.p_competitive) and r.p_competitive < .05) else ""))
    pans.append(dict(title=tt, xlabel=xl_, vals=v, xlim=lim, ticks=tk, color=ON if cl[0] == "B" else PRS))
forest(pans, rows, "f_partition.png", (10.0, 5.2), lab_w=0.25, fs=9.2, tf=0.56, top=0.83)
# drug-resistant patients only: two panels; filled marker and bold only where the competitive P < .05 (dagger); full score filled as the reference row
pans = []
for cl, tt, xl_, lim, tk in [("B_DR", "Relapse hazard, HR\n(n = 106; 440 relapses)", "HR", (0.8, 1.6), (1, 1.25, 1.5)), ("O_DR", "Time with ongoing seizures, OR\n(n = 122)", "OR", (0.7, 2.3), (1, 1.5, 2))]:
    v = {}; sg = {}
    for k, (_, key, _) in enumerate(PR):
        if key is None: continue
        r = d[(d.family == key[0]) & (d.set == key[1]) & (d.cell == cl)].iloc[0]; dg = pd.notna(r.p_competitive) and r.p_competitive < .05; v[k] = (r.est, r.lo, r.hi, r.p, ("† P = " + f"{r.p_competitive:.3f}".replace("0.", ".")) if dg else ((("P = " + f"{r.p_competitive:.2f}".replace("0.", ".")) if pd.notna(r.p_competitive) else ""))); sg[k] = bool(dg) or key[0] == "full"
    pans.append(dict(title=tt, xlabel=xl_, vals=v, xlim=lim, ticks=tk, color=ON if cl[0] == "B" else PRS, sig=sg))
rows_dr = [dict(r, label="Union of 9 categories") if r["label"].startswith("Union of 9") else (dict(r, label="Within 500 kb of a GWAS hit") if r["label"].startswith("Within 500 kb") else r) for r in rows]
forest(pans, rows_dr, "f_partition_dr.png", (7.8, 5.2), lab_w=0.265, fs=9.6, tf=0.64, top=0.86, colors={0: NAVY})
# ------------------------------------------------------------ small diagrams for the four splits
def save(fig, n): fig.savefig(T + n, dpi=220, transparent=True, bbox_inches="tight"); plt.close(fig)
fig, ax = plt.subplots(figsize=(1.6, 1.0)); ax.axis("off"); ax.set_xlim(0, 10); ax.set_ylim(0, 6)
for i, (w, c) in enumerate([(7, PRS), (5, PRS), (8, PRS), (4, GREY)]): ax.add_patch(FancyBboxPatch((1, 4.6 - i * 1.3), w, 0.7, boxstyle="round,pad=0.1", fc=c, ec="none"))
save(fig, "d_genes.png")
fig, ax = plt.subplots(figsize=(1.9, 1.0)); ax.axis("off"); ax.set_xlim(0, 20); ax.set_ylim(0, 6); ax.plot([0, 20], [2, 2], color=GREY, lw=1.5); ax.axvspan(6, 14, ymin=0.15, ymax=0.85, color="#FBE9E7")
for x in [1.5, 3, 4.5, 16, 17.5, 19]: ax.plot([x, x], [1.5, 2.5], color=GREY, lw=2)
for x in [7, 8.5, 11.5, 13]: ax.plot([x, x], [1.5, 2.5], color=ON, lw=2)
ax.plot([10, 10], [1.2, 4.2], color=ON, lw=2.5); ax.plot(10, 4.4, marker="*", color=ON, ms=10); ax.text(10, 0.2, "±500 kb", ha="center", fontsize=8, color=ON); save(fig, "d_loci.png")
fig, ax = plt.subplots(figsize=(2.0, 1.1)); ax.axis("off"); ax.set_xlim(0, 20); ax.set_ylim(0, 10); ax.add_patch(Circle((4, 7), 2.2, fc="#C6DBEF", ec=SF, lw=1.5)); ax.add_patch(Circle((4, 7), 1.1, fc=SF, ec="none")); ax.annotate("", xy=(12.5, 7), xytext=(7, 7), arrowprops=dict(arrowstyle="->", color="black", lw=1.5)); ax.add_patch(Circle((15.5, 7), 2.2, fc="#E6DDF0", ec=PRS, lw=1.5))
for dx in (-0.9, 0, 0.9): ax.add_patch(Circle((15.5 + dx, 7 + (0.5 if dx == 0 else -0.3)), 0.6, fc=PRS, ec="none"))
x = np.linspace(0, 8, 200); pk = lambda c, h: h * np.exp(-((x - c) ** 2) / 0.25)
ax.fill_between(x, 0.5, 0.5 + pk(2, 3) + pk(5.5, 2.2), color=SF); ax.fill_between(x + 11.5, 0.5, 0.5 + pk(5.5, 2.2) + pk(7, 3), color=PRS); ax.text(4, 9.6, "progenitor", ha="center", fontsize=7.5, color=SF); ax.text(15.5, 9.6, "neutrophil", ha="center", fontsize=7.5, color=PRS); save(fig, "d_chromatin.png")
fig, ax = plt.subplots(figsize=(2.0, 1.1)); ax.axis("off"); ax.set_xlim(0, 20); ax.set_ylim(0, 10); ax.text(10, 8.4, "…ACG[C/T]GTA…", ha="center", fontsize=8.5, family="monospace"); ax.annotate("", xy=(10, 5.6), xytext=(10, 7.6), arrowprops=dict(arrowstyle="->", color="black", lw=1.2)); x = np.linspace(0, 20, 300)
ax.plot(x, 1 + 3.2 * np.exp(-((x - 10) ** 2) / 4), color=GREY, lw=1.8); ax.plot(x, 1 + 4.6 * np.exp(-((x - 10) ** 2) / 4), color=ON, lw=1.8); ax.text(15.5, 4.6, "alt", color=ON, fontsize=7.5); ax.text(15.5, 2.6, "ref", color=GREY, fontsize=7.5); save(fig, "d_alphagenome.png")
# ------------------------------------------------------------ heat-map legend (Figure 2) to accompany the cropped panel A
Image.open(M + "figures/fig2.png").crop((760, 2700, 2160, 2880)).save(T + "c_fig2_legend.png"); print("done")
