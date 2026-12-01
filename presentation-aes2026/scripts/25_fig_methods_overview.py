"""Methods figures for the neutrophil-PRS paper."""
import numpy as np, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch, Circle
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans"})
FIG = "/path/to/project/outputs/figures/"; GS, RO, GR = "#1a9850", "#d73027", "#bdbdbd"; ST = ["#fdae61", "#fee08b", "#a6d96a"]; INK, MUTED, EDGE = "#222222", "#555555", "#9e9e9e"
def box(ax, x, y, w, h, title, body, fc="#f7f7f7", ec=EDGE, tc=INK, fs=6.6):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.006,rounding_size=0.012", fc=fc, ec=ec, lw=0.8))
    ax.text(x + 0.012, y + h - 0.016, title, ha="left", va="top", fontsize=7.4, weight="bold", color=tc)
    ax.text(x + 0.012, y + h - 0.048, body, ha="left", va="top", fontsize=fs, color=MUTED, linespacing=1.32)
def arrow(ax, x0, y0, x1, y1, c=EDGE): ax.add_patch(FancyArrowPatch((x0, y0), (x1, y1), arrowstyle="-|>", mutation_scale=9, color=c, lw=1.0, shrinkA=0, shrinkB=0))
# =========================================================================================================== M1 study design
fig = plt.figure(figsize=(12, 6.6)); ax = fig.add_axes([0, 0, 1, 1]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
ax.text(0.02, 0.97, "Study design: from genotypes and clinic notes to seizure-dynamics outcomes", fontsize=11, weight="bold", va="top")
ax.text(0.02, 0.93, "Adult focal epilepsy, Mass General Brigham Biobank; counts are the European-ancestry analysis set unless stated. Colour marks the source: blue genetics, red clinic notes, grey snapshot label, green inference.", fontsize=7.2, color=MUTED, va="top")
X = [0.02, 0.265, 0.51, 0.755]; CW = 0.225; HY = 0.865
for k, (x, t) in enumerate(zip(X, ["1  Data", "2  Processing", "3  Outcomes and models", "4  Inference and checks"])):
    ax.text(x, HY, t, fontsize=9, weight="bold", color=INK)
    if k < 3: arrow(ax, x + CW - 0.035, HY + 0.008, X[k + 1] - 0.012, HY + 0.008)
B, R, Gy, Gn = ("#eef3fb", "#6baed6"), ("#fbeeee", "#f4a582"), ("#f5f5f5", "#bdbdbd"), ("#eef7ee", "#74c476")
def bx(col, y, h, title, body, c): box(ax, X[col], y, CW, h, title, body, fc=c[0], ec=c[1])
# row bands (top to bottom): genetics 0.62-0.84, notes 0.33-0.6, label 0.05-0.31
bx(0, 0.735, 0.105, "Genotypes", "MGB Biobank arrays, imputed: 602 patients;\n307 European ancestry with clinical labels", B)
bx(0, 0.62, 0.1, "Public GWAS summary statistics", "26 immune / inflammatory traits; GGE (positive)\nand height (negative control)", B)
bx(0, 0.43, 0.17, "Clinic notes 2015–2025", "389 patients, 3,123 note-days\nLLM extraction per note: seizures since\nlast visit, frequency, last-seizure date,\nmedications", R)
bx(0, 0.2, 0.2, "Chart-review label (snapshot)", "4-level severity at one review date:\nL1–L2 drug-responsive;\nL3 drug-resistant, now seizure-free;\nL4 drug-resistant, ongoing seizures", Gy)
bx(1, 0.62, 0.22, "Polygenic scores", "Harmonised to HapMap3+ (1.4 M SNPs)\n3 weight methods per trait: LDpred2-auto\n(primary), PRS-CS, lassosum; MHC-excluded\nversions. Gate: rebuilt GGE score r 0.99\nwith the manuscript score", B)
bx(1, 0.33, 0.27, "Visit-level seizure record", "State at each note:\n  S  no seizures since last visit\n  O  ongoing seizures\n  U  not documented (left missing)\nDated seizures from last-seizure dates\n(future dates dropped, capped at the note,\ninterval-bounded imputation)", R)
bx(1, 0.05, 0.26, "Why not the snapshot label alone", "The label disagrees with the notes in\n26 % of drug-resistant patients, and the\nchart-review duration bins encode it\n(a collider). Longitudinal models use\nevery visit and do not depend on when\nthe snapshot was taken.", ("#fff7e6", "#fdae61"))
bx(2, 0.62, 0.22, "Pre-registered analysis set", "4 outcomes x 27 scores x 3 methods\nCovariates: ancestry PCs, onset age,\nsurgery (time-varying); sex, PC3–10, MRI,\nEEG and ASM exposure in sensitivity\nmodels", Gn)
bx(2, 0.475, 0.125, "Model A  visit-report Markov model", "State at every visit (207 patients, 1,377 notes):\nrelapse and remission rates, long-run burden", R)
bx(2, 0.33, 0.125, "Model B  relapse hazard", "Cox model on time since last dated seizure:\n106 drug-resistant patients, 440 relapses", R)
bx(2, 0.05, 0.26, "Cross-sectional outcomes", "Drug resistance (L3+L4 vs L1+L2)\nOngoing vs seizure-free among drug-\nresistant patients (L4 vs L3)\nFirth logistic regression", Gy)
bx(3, 0.62, 0.22, "Decision rule (pre-registered)", "1. BH q < .05, LDpred2-auto, within\n   outcome x method\n2. Same direction, p < .05, second method\n3. Not driven by label-discordant patients\nplus family-wise permutation (1,000x)", Gn)
bx(3, 0.33, 0.27, "Robustness of a lead", "Leave-one-chromosome-out; MHC excluded\nPatient frailty; mixed-effects and\nmisclassification models\nFuller covariates including ASMs\nCorrected vs exactly-dated seizures only\nSubgroups: drug resistance, lesion,\nresection, sex, onset age", Gn)
bx(3, 0.05, 0.26, "Mechanism and biology", "Gene-set, tissue, cell-type and brain-\nchromatin partitions\nTwo-sample MR against epilepsy GWAS\nInstrument check: score vs neutrophil\ncounts recorded in notes\nNext: specimen-dated CBC pull", Gn)
fig.savefig(FIG + "fig_methods_study_design.png", dpi=300); fig.savefig(FIG + "fig_methods_study_design.pdf"); plt.close(fig); print("M1 written")
# =========================================================================================================== M2 models A and B
seiz = np.array([-0.1, 0.6, 1.2, 2.3, 2.45, 4.1]); notes = np.array([0.0, 0.4, 0.9, 1.5, 2.1, 2.7, 3.3, 3.9, 4.6, 5.2])
state = []
for k, t in enumerate(notes):
    prev = notes[k - 1] if k else t - 0.25; s = "O" if np.any((seiz > prev) & (seiz <= t)) else "S"; state.append(s)
state[6] = "U"   # one undocumented visit, to show missing data
fig = plt.figure(figsize=(12, 8.6))
fig.text(0.03, 0.975, "Two ways to model seizure dynamics from clinic notes (illustrative synthetic patient)", fontsize=11, weight="bold", va="top")
fig.text(0.03, 0.948, "The same record is read two ways. Model A uses the state reported at every visit; Model B uses the dated seizures. A polygenic score enters both as a log-linear effect per SD.", fontsize=7.4, color=MUTED, va="top")
# --- row 1: the record
a0 = fig.add_axes([0.08, 0.77, 0.86, 0.13]); a0.set_xlim(-0.4, 5.5); a0.set_ylim(-0.6, 1.4); a0.axis("off")
a0.plot([-0.3, 5.4], [0, 0], color="#888", lw=0.8)
for t in seiz: a0.plot([t, t], [0.2, 0.95], color=RO, lw=2.0)
for t, s in zip(notes, state): a0.scatter(t, 0, s=46, color={"S": GS, "O": RO, "U": GR}[s], edgecolor="white", lw=0.8, zorder=3)
a0.text(-0.4, 1.25, "A synthetic patient's record", fontsize=8, weight="bold", va="center"); a0.text(-0.4, 0.58, "dated seizures", fontsize=6.6, color=RO, va="center"); a0.text(-0.4, -0.3, "clinic visits", fontsize=6.6, color=MUTED, va="center")
for lab, c, x in [("visit reports no seizures since last visit (S)", GS, 1.0), ("visit reports ongoing seizures (O)", RO, 2.75), ("state not documented (U)", GR, 4.2)]:
    a0.scatter(x, -0.52, s=26, color=c, edgecolor="white"); a0.text(x + 0.07, -0.52, lab, fontsize=6.4, va="center", color=MUTED)
a0.text(5.45, 0.18, "years →", fontsize=6.4, color=MUTED, va="bottom", ha="right")
# --- row 2 left: Model A view
a1 = fig.add_axes([0.08, 0.53, 0.40, 0.17]); a1.set_xlim(-0.2, 5.4); a1.set_ylim(-0.5, 1.6); a1.axis("off")
a1.text(-0.2, 1.5, "Model A sees: the state at each visit", fontsize=8.5, weight="bold", va="center")
for k in range(len(notes) - 1):
    s = state[k]; c = {"S": GS, "O": RO, "U": GR}[s]; a1.add_patch(Rectangle((notes[k], 0.15), notes[k + 1] - notes[k], 0.5, fc=c, alpha=0.28, ec="none", lw=0))
for t, s in zip(notes, state): a1.scatter(t, 0.4, s=40, color={"S": GS, "O": RO, "U": GR}[s], edgecolor="white", lw=0.8, zorder=3)
a1.text(2.4, -0.15, "shading: state at the start of each interval; the actual path between\nvisits is unobserved and the likelihood integrates over all paths", ha="center", va="top", fontsize=6.5, color=MUTED)
a1.text(2.4, 1.05, "seizure dates are not used", ha="center", fontsize=6.5, color=MUTED, style="italic")
a2 = fig.add_axes([0.08, 0.27, 0.40, 0.24]); a2.set_xlim(0, 1); a2.set_ylim(0, 1); a2.axis("off")
a2.scatter([0.13, 0.43], [0.7, 0.7], s=1100, c=[GS, RO], edgecolors="none", zorder=2)
a2.text(0.13, 0.7, "S", color="white", fontsize=12, weight="bold", ha="center", va="center", zorder=3); a2.text(0.43, 0.7, "O", color="white", fontsize=12, weight="bold", ha="center", va="center", zorder=3)
a2.add_patch(FancyArrowPatch((0.2, 0.76), (0.36, 0.76), connectionstyle="arc3,rad=-0.35", arrowstyle="-|>", mutation_scale=11, color=RO, lw=1.3)); a2.add_patch(FancyArrowPatch((0.36, 0.64), (0.2, 0.64), connectionstyle="arc3,rad=-0.35", arrowstyle="-|>", mutation_scale=11, color=GS, lw=1.3))
a2.text(0.28, 0.93, r"relapse  $q_{SO}$", ha="center", fontsize=7, color=RO); a2.text(0.28, 0.46, r"remission  $q_{OS}$", ha="center", fontsize=7, color=GS)
eqA = (r"$\log q_{SO} = \alpha_{SO} + \beta_{SO}\,\mathrm{PRS} + \gamma'_{SO}x$" + "\n" + r"$\log q_{OS} = \alpha_{OS} + \beta_{OS}\,\mathrm{PRS} + \gamma'_{OS}x$" + "\n" +
       r"$P(\Delta t) = \exp(Q\,\Delta t)$,   $L = \Pi_i\; P_{s_i s_{i+1}}(t_{i+1}-t_i)$" + "\n" + r"long-run time ongoing $\pi_O = q_{SO}/(q_{SO}+q_{OS})$" + "\n" + r"burden effect: stationary odds $=\exp(\beta_{SO}-\beta_{OS})$")
a2.text(0.56, 0.98, eqA, ha="left", va="top", fontsize=7.2, color=INK, linespacing=1.7)
a2.text(0.0, 0.3, "Extensions: patient random intercepts (mixed CTMC); misclassified visit\nreports (hidden Markov model, estimated error 6–12 %); U visits drop out\nof the likelihood rather than being guessed.", ha="left", va="top", fontsize=6.6, color=MUTED, linespacing=1.35)
# --- row 2 right: Model B view
b1 = fig.add_axes([0.56, 0.53, 0.38, 0.17]); b1.set_xlim(-0.3, 5.4); b1.set_ylim(-0.5, 1.6); b1.axis("off")
b1.text(-0.3, 1.5, "Model B sees: the clock since the last seizure", fontsize=8.5, weight="bold", va="center")
starts = list(seiz); ends = list(seiz[1:]) + [notes[-1]]
for s0, s1 in zip(starts, ends):
    a, b = max(s0, 0), s1
    for lo, hi, c in [(0, 0.5, ST[0]), (0.5, 1.0, ST[1]), (1.0, 99, ST[2])]:
        x0, x1 = max(a, s0 + lo), min(b, s0 + hi)
        if x1 > x0: b1.add_patch(Rectangle((x0, 0.15), x1 - x0, 0.5, fc=c, ec="none"))
for t in seiz[seiz >= 0]: b1.plot([t, t], [0.05, 0.75], color=RO, lw=2)
b1.scatter(notes, [0.95] * len(notes), marker="|", color="#666", s=30)
b1.text(2.5, -0.15, "colour = ILAE remission clock: 0–6 months, 6–12 months, ≥ 12 months\nthe clock resets at every dated seizure", ha="center", va="top", fontsize=6.5, color=MUTED)
b2 = fig.add_axes([0.56, 0.31, 0.38, 0.2]); b2.set_xlim(-0.05, 1.85); b2.set_ylim(-0.7, 6.3)
spl = [(0.1, 0.7, 1, True), (0, 0.6, 1, False), (0, 1.1, 1, False), (0, 0.15, 1, False), (0, 1.65, 1, False), (0, 1.1, 0, False)]
for i, (t0, t1, ev, trunc) in enumerate(spl):
    y = 5 - i
    for lo, hi, c in [(0, 0.5, ST[0]), (0.5, 1.0, ST[1]), (1.0, 9, ST[2])]:
        x0, x1 = max(t0, lo), min(t1, hi)
        if x1 > x0: b2.add_patch(Rectangle((x0, y - 0.3), x1 - x0, 0.6, fc=c, ec="none"))
    if trunc: b2.add_patch(Rectangle((0, y - 0.3), t0, 0.6, fc="none", ec="#888", ls=":", lw=0.8))
    b2.plot(t1, y, marker="x" if ev else "o", color=RO if ev else "#444", ms=6 if ev else 4.5, mfc="white" if not ev else RO, mew=1.4)
    b2.text(-0.07, y, f"spell {i + 1}", ha="right", va="center", fontsize=6.3, color=MUTED)
b2.set_yticks([]); b2.spines[["top", "right", "left"]].set_visible(False); b2.set_xlabel("time since last seizure (years)", fontsize=7); b2.tick_params(labelsize=6.5)
b2.text(1.83, 5.0, "× relapse (event)\n○ censored at last visit\n⋯ entered mid-spell\n   (left truncation)", ha="right", va="top", fontsize=6.4, color=MUTED, linespacing=1.4)
fig.text(0.56, 0.255, r"$h_{ij}(t) = h_0(t)\,\exp(\beta\,\mathrm{PRS}_i + \gamma' x_{ij}(t))$,  $t$ = time since patient $i$'s last seizure, spell $j$", fontsize=7.4, color=INK)
fig.text(0.56, 0.225, "Repeated spells per patient: cluster-robust (sandwich) errors; gamma frailty as sensitivity.\nRemission is not modelled separately: once a seizure is dated, the clock is known.", fontsize=6.6, color=MUTED, va="top", linespacing=1.35)
# --- row 3: what each buys and costs
for x, title, good, bad in [(0.08, "Model A", "Uses every visit, including visits without a\nseizure date. Insensitive to date errors.\nGives an interpretable long-run burden.",
                             "Paths between visits are unobserved, so the\nrelapse-vs-remission split is model-dependent\n(it flips under the misclassification model):\nquote the long-run burden."),
                            (0.56, "Model B", "Exact timing and many events (440 relapses\nin 106 drug-resistant patients). Clock has\nclinical meaning (ILAE remission stages).",
                             "Depends on extracted last-seizure dates\n(corrected and re-checked with exactly dated\nseizures only). Patients need dated seizures.")]:
    ax3 = fig.add_axes([x, 0.035, 0.38, 0.15]); ax3.set_xlim(-0.02, 1.02); ax3.set_ylim(0, 1.05); ax3.axis("off")
    ax3.text(0, 0.98, title, fontsize=8.5, weight="bold", va="top")
    ax3.add_patch(FancyBboxPatch((0.0, 0.05), 0.48, 0.72, boxstyle="round,pad=0.01,rounding_size=0.03", fc="#eef7ee", ec="#74c476", lw=0.8)); ax3.text(0.02, 0.72, "buys", fontsize=7, weight="bold", va="top", color="#238b45"); ax3.text(0.02, 0.58, good, fontsize=6.5, va="top", color=MUTED, linespacing=1.35)
    ax3.add_patch(FancyBboxPatch((0.52, 0.05), 0.48, 0.72, boxstyle="round,pad=0.01,rounding_size=0.03", fc="#fff7e6", ec="#fdae61", lw=0.8)); ax3.text(0.54, 0.72, "costs", fontsize=7, weight="bold", va="top", color="#d94801"); ax3.text(0.54, 0.58, bad, fontsize=6.5, va="top", color=MUTED, linespacing=1.35)
fig.savefig(FIG + "fig_methods_models_AB.png", dpi=300); fig.savefig(FIG + "fig_methods_models_AB.pdf"); print("M2 written")
