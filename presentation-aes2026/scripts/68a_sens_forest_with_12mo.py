"""Sensitivity and subgroup forest of 52a with one added row, the alternative outcome of analysis 67 (time from entry to first 12-month seizure freedom, Cox;)."""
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
rb = pd.read_csv(O + "30_robustness_forest.csv"); g = lambda lab: rb[rb.label == lab].iloc[0]; rows = [dict(label="Per SD of PRS", head=True)]; vals = {}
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
r67 = pd.read_csv(O + "67_results.csv"); r67 = r67[(r67.exposure == "neut_ldpred2") & (r67.analysis == "primary covariates") & (r67.cell == "drug-resistant patients")].iloc[0]
addrow("Alternative outcome (HR < 1 = slower)", head=True); addrow("Time to first 12-month seizure freedom", (float(r67.hr), float(r67.lo), float(r67.hi), float(r67.p), pfmt(float(r67.p))))
forest([dict(title="Relapse hazard, HR per SD (recurrent-event Cox)", xlabel="HR per SD", vals=vb, xlim=(0.55, 1.7), ticks=(0.6, 0.8, 1, 1.25, 1.5), color=ON), dict(title="Time with ongoing seizures, OR per SD (two-state model)", xlabel="OR per SD", vals=vo, xlim=(0.7, 3.4), ticks=(1, 1.5, 2, 3), color=PRS)], rows, "f_robust_12mo.png", (12.3, 5.75), lab_w=0.2, fs=9, tf=0.52)
