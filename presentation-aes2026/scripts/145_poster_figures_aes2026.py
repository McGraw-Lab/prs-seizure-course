"""Figures for the AES 2026 poster (3.243), drawn at poster scale (22-pt base font for a 16.6-in column) from aggregate results already in the repository."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 22, "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 1.6, "xtick.major.width": 1.6, "ytick.major.width": 1.6, "xtick.major.size": 6, "ytick.major.size": 6, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; F = "/path/to/project/docs/poster/AES2026/figures/"; INK, MUTE, ACC, GREY, PRS, ORG, GRN, RED = "#1F1F1F", "#5A5A5A", "#2A78D6", "#8A8A8A", "#6A3D9A", "#D9822B", "#1B9E77", "#D73027"
def save(fig, name):
    for ext in ("png", "pdf"): fig.savefig(F + name + "." + ext, dpi=300)
    plt.close(fig)
pv = lambda p: "P < .001" if p < .001 else ("P = " + (f"{p:.3f}" if p < .01 else f"{p:.2f}").lstrip("0"))
# ------------------------------------------------------------ A: immune panel
d = pd.read_csv(O + "09_associations_v2.csv"); d = d[(d.method == "ldpred2_auto") & (d.outcome == "3 fraction of follow-up ongoing (all)") & (~d.control)].sort_values("effect", ascending=False).reset_index(drop=True)
NM = {"neutrophil_count": "Neutrophil count", "lymphocyte_count": "Lymphocyte count", "multiple_sclerosis_gw": "Multiple sclerosis (2021)", "IL18": "Interleukin-18", "celiac": "Celiac disease", "TNF": "TNF-α", "covid19_hospitalised": "COVID-19 hospitalization", "monocyte_count": "Monocyte count", "CRP": "C-reactive protein", "crohns": "Crohn disease", "ulcerative_colitis": "Ulcerative colitis", "multiple_sclerosis": "Multiple sclerosis (2013)", "IBD": "Inflammatory bowel disease",
      "atopic_dermatitis": "Atopic dermatitis", "IL6": "Interleukin-6", "sTREM2_serum": "Soluble TREM2", "ankylosing_spondylitis": "Ankylosing spondylitis", "eosinophil_count": "Eosinophil count", "psoriasis": "Psoriasis", "SLE": "Systemic lupus", "asthma": "Asthma", "type1_diabetes": "Type 1 diabetes", "alzheimers": "Alzheimer disease", "rheumatoid_arthritis": "Rheumatoid arthritis", "hypothyroidism": "Hypothyroidism"}
assert len(d) == 25 and all(t in NM for t in d.trait); fig = plt.figure(figsize=(16.6, 8.6)); half = 13
for j, sub in enumerate([d.iloc[:half], d.iloc[half:]]):
    ax = fig.add_axes([0.235 + j * 0.5, 0.11, 0.2, 0.85]); ax.set_xscale("log"); ax.axvline(1, color="#555", ls=":", lw=1.6)
    for i, r in enumerate(sub.itertuples()):
        top = r.trait == "neutrophil_count"; col = PRS if top else GREY; sg = r.q_bh < .05
        ax.plot([r.lo, r.hi], [i, i], color=col, lw=3.4 if top else 2.6); ax.plot(r.effect, i, "o", ms=15 if top else 12, color=col, mfc=col if sg else "white", mew=2.6)
        ax.text(-0.05, i, NM[r.trait], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=21, color=PRS if top else INK, weight="bold" if top else "normal")
        ax.text(1.05, i, f"{r.effect:.2f}" + (f"  q = {r.q_bh:.3f}".replace("0.", ".") if top else ""), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=20, color=PRS if top else MUTE, weight="bold" if top else "normal")
    ax.set_xlim(0.65, 1.75); ax.set_xticks([0.75, 1, 1.5]); ax.set_xticklabels(["0.75", "1", "1.5"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(half - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("OR per SD (95% CI)", fontsize=20)
save(fig, "figA")
# ------------------------------------------------------------ B: Markov curves and long-run share
C = pd.read_csv(O + "123b_curves.csv"); C = C[C.dr == 1]; LR = pd.read_csv(O + "123b_longrun.csv"); E = pd.read_csv(O + "123b_effects.csv"); g = lambda q: E[(E.term == "z") & E.quantity.str.startswith(q)].iloc[0]
TC = {-1.5: "#1A9850", 0.0: "#FDAE61", 1.5: RED}; TL = {-1.5: "PRS −1.5 SD", 0.0: "PRS mean", 1.5: "PRS +1.5 SD"}; fig = plt.figure(figsize=(16.6, 6.6))
for j, (cv, ttl, yl, q, qn) in enumerate([("ongoing | seizure-free at visit", "After a seizure-free visit", "P(ongoing seizures)", "relapse rate ratio", "Relapse rate ratio"), ("seizure-free | ongoing at visit", "After a visit with seizures", "P(seizure-free)", "remission rate ratio", "Remission rate ratio")]):
    ax = fig.add_axes([0.065 + j * 0.325, 0.15, 0.235, 0.6])
    for z_ in (-1.5, 0.0, 1.5): x = C[(C.curve == cv) & np.isclose(C.z, z_)]; ax.fill_between(x.t, x.lo, x.hi, color=TC[z_], alpha=0.14, lw=0); ax.plot(x.t, x.est, color=TC[z_], lw=4, label=TL[z_])
    ax.set_xlim(0, 3); ax.set_ylim(0, 1); ax.set_xticks([0, 1, 2, 3]); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"]); ax.set_xlabel("Years after the visit", fontsize=20); ax.set_ylabel(yl, fontsize=20, labelpad=2)
    r = g(q); fig.text(0.065 + j * 0.325, 0.985, ttl, fontsize=22, weight="bold", va="top", color=INK); fig.text(0.065 + j * 0.325, 0.905, f"{qn} per SD\n{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f}), {pv(r.p)}", fontsize=19, va="top", color=INK if r.p < .05 else MUTE, linespacing=1.2)
    if j == 0: ax.legend(fontsize=18, frameon=False, loc="lower right", handlelength=1.3, labelspacing=0.2, borderaxespad=0.1)
ax = fig.add_axes([0.725, 0.15, 0.265, 0.6]); x = LR[LR.dr == 1]; ax.fill_between(x.z, x.lo, x.hi, color=PRS, alpha=0.14, lw=0); ax.plot(x.z, x.est, color=PRS, lw=4); x0 = LR[LR.dr == 0]; ax.plot(x0.z, x0.est, color=GREY, lw=3, ls=(0, (4, 2)))
for z_ in (-1.5, 0.0, 1.5): e = float(x[np.isclose(x.z, z_)].est.iloc[0]); ax.plot(z_, e, "o", ms=15, color=TC[z_], mec="white", mew=1.5, zorder=5); ax.text(z_ - 0.12, e + 0.07, f"{e:.2f}", ha="right", fontsize=19, color=INK, weight="bold")
ax.text(2.4, float(x0.est.iloc[-1]) - 0.2, "not drug-\nresistant", ha="right", va="top", fontsize=17, color=MUTE, linespacing=1.0); ax.set_xlim(-2.5, 2.5); ax.set_ylim(0, 1); ax.set_xticks([-2, 0, 2]); ax.set_yticks([0, 0.5, 1]); ax.set_yticklabels(["0", "0.5", "1"]); ax.set_xlabel("Neutrophil-count PRS, SD", fontsize=20); ax.set_ylabel("Long-run share of time", fontsize=20, labelpad=2)
r = g("long-run odds"); fig.text(0.715, 0.985, "Time with ongoing seizures", fontsize=22, weight="bold", va="top", color=INK); fig.text(0.715, 0.905, f"Long-run odds ratio per SD\n{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f}), {pv(r.p)}", fontsize=19, va="top", color=INK, linespacing=1.2)
save(fig, "figB")
# ------------------------------------------------------------ C: undocumented seizures, bracket
R = pd.read_csv(O + "127b_results.csv"); R = R[R.method == "LDpred2-auto"]; gr = lambda a, m, s: R[(R.analysis.str.startswith(a)) & (R.model == m) & (R.set == s)].iloc[0]
ROWS = [("Reported dates only", "relapse hazard", "0 primary", "gap", INK), ("Low end: intervals with monthly or\nmore frequent seizures censored", "relapse hazard", "A3", "gap", ACC), ("High end: simulated seizure diary", "seizure count", "B2 negative-binomial count model, rates x 1.0", "nb", ORG)]
fig = plt.figure(figsize=(16.6, 4.9))
for j, (st, ttl) in enumerate([("all patients + DR", "All patients"), ("drug-resistant", "Drug-resistant")]):
    ax = fig.add_axes([0.47 + j * 0.27, 0.2, 0.1, 0.62]); ax.set_xscale("log"); ax.axvline(1, color="#555", ls=":", lw=1.6)
    for i, (lab, sub, a, m, col) in enumerate(ROWS):
        r = gr(a, m, st); sg = r.p < .05; ax.plot([r.lo, r.hi], [i, i], color=col, lw=3.4); ax.plot(r.est, i, "o", ms=16, color=col, mfc=col if sg else "white", mew=2.6); ax.text(1.1, i, f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=20, color=INK, weight="bold" if sg else "normal")
        if j == 0: ax.text(-4.55, i - 0.12, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=21, color=INK, weight="bold", linespacing=1.1); ax.text(-4.55, i + (0.4 if "\n" in lab else 0.28), sub, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=18, color=MUTE)
    ax.set_xlim(0.85, 2.4); ax.set_xticks([1, 1.5, 2]); ax.set_xticklabels(["1", "1.5", "2"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ROWS) - 0.4, -0.55); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_title(ttl, fontsize=21, weight="bold", loc="left", pad=8, color=INK); ax.set_xlabel("Ratio per SD", fontsize=19)
save(fig, "figC")
# ------------------------------------------------------------ D: prediction model, ROC and SHAP
PF = pd.read_csv(O + "136b_performance.csv"); RO = pd.read_csv(O + "136b_roc.csv"); SM = pd.read_csv(O + "142b_shap_summary.csv"); SO = pd.read_csv(O + "142b_shap_source.csv"); SH = pd.read_csv("/path/to/project/genetic_data/derived/immune_prs/bracket/shap_visits.csv")
A_, B_, P_ = "A clinical", "B clinical + PRS", "P PRS alone"; COL = {A_: MUTE, B_: PRS, P_: "#C4A6DC"}; LAB = {A_: "Clinical", B_: "Clinical + PRS", P_: "PRS alone"}; gp = lambda m, k: PF[(PF.set == "all patients") & (PF.model == m) & (PF.measure == k)].iloc[0]
SC_ = {"language model": GRN, "chart review": ORG, "hospital record": GREY, "genotype": PRS}; NS = {"dr": "Drug resistance", "ltsl": "Time since last seizure", "surg": "Prior surgery", "onset_young": "Onset before 18 y", "age10": "Age", "female": "Female", "prs": "Neutrophil-count PRS", "lnrel": "Earlier relapses"}
fig = plt.figure(figsize=(16.6, 9.2)); ax = fig.add_axes([0.07, 0.36, 0.25, 0.47]); ax.plot([0, 1], [0, 1], color="#bbb", lw=1.4, ls=":")
for m in (P_, A_, B_): r = RO[RO.model == m].sort_values("threshold", ascending=False); ax.plot(1 - r.spec, r.sens, color=COL[m], lw=4 if m != P_ else 3, ls="-" if m != B_ else (0, (4, 1.5)))
ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_xticks([0, 0.5, 1]); ax.set_yticks([0, 0.5, 1]); ax.set_xlabel("1 − specificity", fontsize=20); ax.set_ylabel("Sensitivity", fontsize=20); fig.text(0.01, 0.99, "Discrimination (out of fold)", fontsize=22, weight="bold", va="top", color=INK)
for k, m in enumerate((A_, B_, P_)): r = gp(m, "cindex"); fig.text(0.01 + k * 0.125, 0.92, f"{LAB[m]}\n{r.est:.2f}", fontsize=19, color=COL[m] if m != P_ else "#9A78BD", va="top", weight="bold", linespacing=1.15)
dd = gp("B minus A", "cindex"); fig.text(0.07, 0.25, f"C index. Adding the PRS:\n{dd.est:+.2f} ({dd.lo:+.2f} to {dd.hi:+.2f})", fontsize=19, color=INK, va="top", linespacing=1.2)
fig.text(0.4, 0.99, "What moves each prediction (SHAP values)", fontsize=22, weight="bold", va="top", color=INK); fig.text(0.4, 0.935, "One dot per visit; right = toward staying seizure-free; red = high value", fontsize=17.5, va="top", color=MUTE)
TOP = list(SM.term[:7]); ax = fig.add_axes([0.655, 0.24, 0.27, 0.63]); rng = np.random.default_rng(1); ax.axvline(0, color="#555", ls=":", lw=1.6)
for i, t in enumerate(TOP):
    x = SH[SH.term == t]; h, e = np.histogram(x.shap, bins=40); dens = h[np.clip(np.digitize(x.shap, e) - 1, 0, 39)] / max(h.max(), 1); y = i + rng.uniform(-1, 1, len(x)) * 0.36 * np.maximum(dens, 0.12)
    ax.scatter(x.shap, y, c=np.clip(x.value_z, -2, 2), cmap="coolwarm", vmin=-2, vmax=2, s=42, lw=0, alpha=0.85); src_ = SM[SM.term == t].source.iloc[0]
    ax.text(-0.03, i, NS[t], transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=20, color=SC_[src_], weight="bold" if i < 3 else "normal"); ax.text(1.02, i, f"{100 * float(SM[SM.term == t].share.iloc[0]):.0f}%", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=20, color=INK)
ax.set_ylim(len(TOP) - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(-2.2, 2.2); ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_xlabel("Contribution (log-odds)", fontsize=19)
bx = fig.add_axes([0.01, 0.0, 0.98, 0.075]); bx.axis("off"); bx.set_xlim(0, 1); bx.set_ylim(0, 1); x0 = 0; LB = {"language model": "Notes, read by the language model", "chart review": "Chart review", "hospital record": "Record", "genotype": "PRS"}
for r in SO.itertuples(): bx.barh(0.5, r.share, left=x0, height=1, color=SC_[r.source]); bx.text(x0 + r.share / 2, 0.5, f"{LB[r.source]} {100 * r.share:.0f}%", ha="center", va="center", fontsize=18.5, color="white", weight="bold"); x0 += r.share
fig.text(0.01, 0.125, "Where the model’s information comes from", fontsize=20, color=INK, weight="bold", va="top")
save(fig, "figD"); print("wrote figA-D")
