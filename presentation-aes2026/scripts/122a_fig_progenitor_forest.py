"""Compact forest for the combined 'measured counts and progenitor regions' slide of AES deck v32."""
import pandas as pd, matplotlib, shutil
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from PIL import Image
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; T = "/path/to/scratch/v32/"; PRS, ON, NAVY, INK = "#6a3d9a", "#b2182b", "#14214b", "#222b38"
d = pd.read_csv(O + "immune_prs/50_partition_symmetric.csv")
ROWS = [("Full score", ("full", "Full score (MHC included)")), ("Chromatin accessibility", None), ("Open in progenitors only", ("chromatin", "Prog_only")), ("Open in neutrophils only", ("chromatin", "Neut_only")), ("Open in both", ("chromatin", "Both_prog_and_neut")), ("Open in neither", ("chromatin", "Neither")),
        ("Predicted effect (AlphaGenome)", None), ("Progenitors only", ("AlphaGenome", "Prog_only")), ("Neutrophils only", ("AlphaGenome", "Neut_only")), ("Both", ("AlphaGenome", "Both")), ("Neither", ("AlphaGenome", "Neither"))]
fig = plt.figure(figsize=(7.6, 4.3)); n = len(ROWS)
for j, (cl, ttl, lim, tk, col) in enumerate([("B_DR", "Relapse hazard, HR per SD\n(n = 106; 440 relapses)", (0.8, 1.6), (1, 1.25, 1.5), ON), ("O_DR", "Time with ongoing seizures,\nOR per SD (n = 122)", (0.7, 2.3), (1, 1.5, 2), PRS)]):
    ax = fig.add_axes([0.30 + j * 0.32, 0.12, 0.11, 0.72]); ax.set_xscale("log"); ax.axvline(1, color="#555", ls=":", lw=0.9)
    for i, (lab, key) in enumerate(ROWS):
        if j == 0: fig.text(0.01 if (key is None or i == 0) else 0.03, 0, "", fontsize=1); ax.text(-2.68 if (key is None or i == 0) else -2.52, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=10, weight="bold" if (key is None or i == 0) else "normal", color=NAVY if (key is None or i == 0) else INK)
        if key is None: continue
        r = d[(d.family == key[0]) & (d.set == key[1]) & (d.cell == cl)].iloc[0]; dg = pd.notna(r.p_competitive) and r.p_competitive < .05; full = key[0] == "full"; c_ = NAVY if full else col
        ax.plot([r.lo, r.hi], [i, i], color=c_, lw=1.8); ax.plot(r.est, i, "s", ms=7.5, color=c_, mfc=c_ if (dg or full) else "white", mew=1.6)
        t = f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("" if pd.isna(r.p_competitive) else (("  † P = " + f"{r.p_competitive:.3f}".replace("0.", ".")) if dg else ("  P = " + f"{r.p_competitive:.2f}".replace("0.", "."))))
        ax.text(1.08, i, t, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.2, weight="bold" if (dg or full) else "normal", color=INK)
    ax.set_xlim(*lim); ax.set_xticks(tk); ax.set_xticklabels([str(x) for x in tk]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(n - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=9)
    ax.set_title(ttl, loc="left", fontsize=10, weight="bold", color=INK, pad=6)
fig.savefig(T + "f_progenitor.png", dpi=250); shutil.copy(T + "f_progenitor.png", O + "figures/fig_122_progenitor_forest.png")
Image.open("/path/to/project/manuscripts/neutrophil_prs_jama_neurology/figures/fig4.png").crop((64, 40, 1010, 1130)).save(T + "c_fig4A_x.png"); print("wrote")
