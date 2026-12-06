"""Forest of 122a (kept) for the combined counts-and-progenitor slide, with the relapse column replaced by the bracket (131c)."""
import pandas as pd, matplotlib, shutil
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/"; T = "/path/to/scratch/v32/"; PRS, LC, HC, NAVY, INK = "#6a3d9a", "#5b6675", "#e08214", "#14214b", "#222b38"
d = pd.read_csv(O + "immune_prs/131c_partition_bracket.csv"); d0 = pd.read_csv(O + "immune_prs/50_partition_symmetric.csv"); nm = lambda s: {"Both_prog_and_neut": "Both_prog_and_neut"}.get(s, s)
ROWS = [("Full score", ("full", "Full score (MHC included)")), ("Chromatin accessibility", None), ("Open in progenitors only", ("chromatin", "Prog_only")), ("Open in neutrophils only", ("chromatin", "Neut_only")), ("Open in both", ("chromatin", "Both_prog_and_neut")), ("Open in neither", ("chromatin", "Neither")),
        ("Predicted effect (AlphaGenome)", None), ("Progenitors only", ("AlphaGenome", "Prog_only")), ("Neutrophils only", ("AlphaGenome", "Neut_only")), ("Both", ("AlphaGenome", "Both")), ("Neither", ("AlphaGenome", "Neither"))]
nL = 68; fig = plt.figure(figsize=(10.2, 4.3)); n = len(ROWS)
COLS = [(d, "L_DR", "Low end: relapse hazard,\nmonthly+ censored (HR)", (0.7, 2.3), (1, 1.5, 2), LC), (d, "H_DR", "High end: seizure count,\nimputed diary (ratio)", (0.6, 3.6), (1, 2, 3), HC), (d0, "O_DR", "Time with ongoing\nseizures (OR; unchanged)", (0.7, 2.3), (1, 1.5, 2), PRS)]
for j, (D, cl, ttl, lim, tk, col) in enumerate(COLS):
    ax = fig.add_axes([0.235 + j * 0.262, 0.12, 0.075, 0.72]); ax.set_xscale("log"); ax.axvline(1, color="#555", ls=":", lw=0.9)
    for i, (lab, key) in enumerate(ROWS):
        hd = key is None or i == 0
        if j == 0: ax.text(-3.05 if hd else -2.9, i, lab, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.6, weight="bold" if hd else "normal", color=NAVY if hd else INK)
        if key is None: continue
        r = D[(D.family == key[0]) & (D.set == key[1]) & (D.cell == cl)].iloc[0]; dg = pd.notna(r.p_competitive) and r.p_competitive < .05; full = key[0] == "full"; c_ = NAVY if full else col
        ax.plot([max(r.lo, lim[0]), min(r.hi, lim[1])], [i, i], color=c_, lw=1.8); ax.plot(r.est, i, "s", ms=7, color=c_, mfc=c_ if (dg or full) else "white", mew=1.6)
        t = f"{r.est:.2f} ({r.lo:.2f}-{r.hi:.2f})" + ("" if pd.isna(r.p_competitive) else (("  † P = " + f"{r.p_competitive:.3f}".replace("0.", ".")) if dg else ("  P = " + f"{r.p_competitive:.2f}".replace("0.", "."))))
        ax.text(1.08, i, t, transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.6, weight="bold" if (dg or full) else "normal", color=INK)
    ax.set_xlim(*lim); ax.set_xticks(tk); ax.set_xticklabels([str(x) for x in tk]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(n - 0.5, -0.6); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=8.8)
    ax.set_title(ttl, loc="left", fontsize=9.4, weight="bold", color=INK, pad=6, linespacing=1.1)
fig.savefig(T + "f_progenitor_bracket.png", dpi=250); shutil.copy(T + "f_progenitor_bracket.png", O + "figures/fig_131_progenitor_bracket.png"); print("wrote")
