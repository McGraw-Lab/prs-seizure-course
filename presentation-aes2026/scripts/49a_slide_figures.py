"""Figures for the revised talk deck (v2)."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
T = "/path/to/scratch/slides_v2/"; M = "/path/to/project/manuscripts/neutrophil_prs_jama_neurology/"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 13, "axes.spines.top": False, "axes.spines.right": False})
SF, ON, GREY, NAVY, PRS = "#2166AC", "#B2182B", "#9AA3AF", "#1B2A41", "#6A3D9A"
# ---- crops of manuscript figures (full-resolution pixel boxes)
def crop(src, box, name): Image.open(M + src).crop(box).save(T + name)
crop("figures/fig2.png", (0, 30, 2160, 900), "c_fig2A.png"); crop("figures/fig2.png", (0, 925, 2160, 2880), "c_fig2B.png")
crop("figures/fig3.png", (0, 90, 2250, 780), "c_fig3ABC.png"); crop("figures/fig1.png", (1180, 1700, 2180, 2480), "c_fig1_modelB.png")
crop("figures/fig4.png", (40, 1290, 2220, 2460), "c_fig4CD.png"); crop("figures/fig4.png", (64, 40, 935, 1020), "c_fig4A.png")
for f in ("efig7_prs_dr_transitions", "efig8_prs_dr_timelines"): Image.open(M + "supplement/figures/" + f + ".png").save(T + "c_" + f + ".png")
# ---- icons
fig, ax = plt.subplots(figsize=(1.2, 2.2)); y = np.linspace(0, 4 * np.pi, 300); ax.plot(np.sin(y), y, color=SF, lw=4); ax.plot(-np.sin(y), y, color=ON, lw=4)
for yy in np.linspace(0.4, 4 * np.pi - 0.4, 12): ax.plot([-np.sin(yy), np.sin(yy)], [yy, yy], color=GREY, lw=2)
ax.axis("off"); fig.savefig(T + "i_dna.png", dpi=200, transparent=True, bbox_inches="tight"); plt.close(fig)
rng = np.random.default_rng(3); fig, ax = plt.subplots(figsize=(3.2, 1.6)); x = np.arange(600); v = rng.exponential(0.9, 600)
for c, h in [(90, 7), (260, 5.2), (410, 9), (520, 4.6)]: v[c - 6:c + 6] += h * np.exp(-0.5 * ((np.arange(-6, 6)) / 2.5) ** 2)
ax.scatter(x, v, s=5, c=np.where((x // 60) % 2 == 0, NAVY, GREY)); ax.axhline(4.2, color=ON, lw=1, ls="--"); ax.set_xticks([]); ax.set_yticks([]); ax.set_xlabel("genome position", fontsize=11); ax.set_ylabel("−log10 P", fontsize=11)
fig.savefig(T + "i_manhattan.png", dpi=200, transparent=True, bbox_inches="tight"); plt.close(fig)
fig, ax = plt.subplots(figsize=(3.2, 1.6)); z = np.linspace(-3.5, 3.5, 300); d = np.exp(-z ** 2 / 2); ax.fill_between(z, d, color="#D9D2E9"); ax.plot(z, d, color=PRS, lw=2); ax.plot([1.6, 1.6], [0, np.exp(-1.28)], color=ON, lw=2.5); ax.scatter([1.6], [np.exp(-1.28)], color=ON, zorder=3, s=40)
ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xticks([-2, 0, 2]); ax.set_xlabel("polygenic score, SD", fontsize=11); fig.savefig(T + "i_bell.png", dpi=200, transparent=True, bbox_inches="tight"); plt.close(fig)
# ---- background: synthetic trajectories and the effect of a single assessment date
def bars(ax, y, segs, h=0.55):
    for a, b, s in segs: ax.barh(y, b - a, left=a, height=h, color=SF if s == "S" else ON, edgecolor="none")
P = [("Seizure-free on medication,\none later relapse", [(0, 1, "O"), (1, 6.3, "S"), (6.3, 6.9, "O"), (6.9, 10, "S")], []),
     ("Drug-resistant; remission\nafter a medication change", [(0, 6, "O"), (6, 8.5, "S"), (8.5, 10, "O")], [(6, "medication change")]),
     ("Drug-resistant; surgery;\nlate relapse", [(0, 2.5, "O"), (2.5, 7.5, "S"), (7.5, 10, "O")], [(2.5, "surgery")]),
     ("Drug-resistant; ongoing\nwith a brief remission", [(0, 3.8, "O"), (3.8, 4.8, "S"), (4.8, 10, "O")], [])]
fig, ax = plt.subplots(figsize=(8.6, 5.6))
for i, (lab, segs, ev) in enumerate(P):
    y = len(P) - 1 - i; bars(ax, y, segs); ax.text(-0.25, y, lab, ha="right", va="center", fontsize=12.5)
    for t, l in ev: ax.plot([t], [y + 0.42], marker="v", color="black", ms=8); ax.text(t, y + 0.5, l, ha="center", va="bottom", fontsize=10.5)
for t, l in [(4.2, "assessment at year 4"), (9.2, "assessment at year 9")]: ax.axvline(t, color="black", ls="--", lw=1.4); ax.text(t, len(P) - 0.18, l, ha="center", va="bottom", fontsize=11.5, fontweight="bold")
ax.set_xlim(0, 10); ax.set_ylim(-0.6, len(P) + 0.25); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Years of follow-up (synthetic examples)")
ax.barh([-9], [1], color=SF, label="Seizure-free"); ax.barh([-9], [1], color=ON, label="Ongoing seizures"); ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, frameon=False, fontsize=12)
fig.savefig(T + "s_trajectories.png", dpi=200, bbox_inches="tight"); plt.close(fig)
# ---- two-state model: two synthetic patients, visit states
def visits(ax, y, ts, st, lab):
    for a, b, s in zip(ts[:-1], ts[1:], st[:-1]): ax.barh(y, b - a, left=a, height=0.34, color=SF if s == "S" else ON, alpha=0.28, edgecolor="none")
    ax.scatter(ts, [y] * len(ts), c=[SF if s == "S" else ON for s in st], s=95, zorder=3, edgecolor="white"); ax.text(-0.15, y + 0.42, lab, ha="left", va="bottom", fontsize=12.5, fontweight="bold")
fig, ax = plt.subplots(figsize=(7.2, 3.3))
visits(ax, 1.5, [0, 0.5, 1.1, 1.9, 2.4, 3.2, 4.0, 4.6, 5.5, 6.2], list("OOOSOOOOOO"), "Patient with mostly ongoing seizures: 1 remission, 1 relapse in 9 intervals")
visits(ax, 0, [0, 0.7, 1.5, 2.2, 3.1, 3.9, 4.8, 5.4, 6.2], list("SSSSOSSSS"), "Patient who is mostly seizure-free: 1 relapse, 1 remission in 8 intervals")
ax.set_xlim(-0.2, 6.5); ax.set_ylim(-0.5, 2.4); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("Years from first visit (synthetic); each dot is a clinic visit")
fig.savefig(T + "s_twostate_patients.png", dpi=200, bbox_inches="tight"); plt.close(fig)
# ---- covariate balance before and after entropy balancing (aggregate data, relapse set)
b = pd.read_csv("/path/to/project/outputs/immune_prs/37_balance.csv"); b = b[(b.outcome == "relapse") & (b.method == "ebal")]; b = b[b.covset == b.covset.iloc[0]].copy()
ren = {"age_onset_binned": "Onset age ", "age_first": "Age at first note", "female": "Sex (female)", "imaging_categorynonspecific": "MRI: nonspecific", "imaging_categoryother_lesion": "MRI: other lesion", "imaging_categoryHS": "MRI: hippocampal sclerosis", "asm_base": "ASM count, first visit", "myelo": "CBZ/OXC/PHT/VPA ever", "eeg_any_abnormal": "EEG abnormal"}
def nice(t):
    for k, v in ren.items():
        if t.startswith(k): r = t[len(k):]; return (v + r).strip() if v.endswith((" ", ": ")) else v
    return t
b["lab"] = [nice(t) for t in b.term]; b = b.iloc[::-1]
fig, ax = plt.subplots(figsize=(5.2, 5.6)); yy = np.arange(len(b)); ax.axvline(0, color="black", lw=0.8); ax.axvspan(-0.1, 0.1, color="#EEF2F7")
ax.scatter(b.r_unweighted, yy, s=55, facecolor="white", edgecolor=ON, lw=1.8, label="Before weighting", zorder=3); ax.scatter(b.r_weighted, yy, s=55, color=SF, label="After entropy balancing", zorder=4)
ax.set_yticks(yy); ax.set_yticklabels(b.lab, fontsize=10); ax.set_xlim(-0.32, 0.32); ax.set_xlabel("Correlation of covariate with PRS"); ax.legend(loc="upper center", bbox_to_anchor=(0.35, 1.1), ncol=2, frameon=False, fontsize=10.5, columnspacing=0.8, handletextpad=0.2)
fig.savefig(T + "s_balance.png", dpi=200, bbox_inches="tight"); plt.close(fig); print("terms in balance plot:", len(b), "| max |r| before:", round(b.r_unweighted.abs().max(), 3), "| after:", round(b.r_weighted.abs().max(), 6))
