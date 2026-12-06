"""Forest for the covariate-balancing slide under the bracket (131b), replacing f_balance.png of 52a (kept)."""
import numpy as np, pandas as pd, matplotlib, shutil
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False})
O = "/path/to/project/outputs/immune_prs/"; B = pd.read_csv(O + "131b_balance.csv"); m = pd.read_csv(O + "37_estimates.csv"); LC, HC, PRS, INK, NAVY = "#5B6675", "#E08214", "#6A3D9A", "#222B38", "#14214B"
ROWS = [("Primary model, same patients", "Primary model, same patients", "paper model in these patients (base covariates)"), ("Regression adjustment, 17 covariates", "Regression adjustment, 17 covariates", "regression adjustment, FULL set, no weights"), ("Entropy balancing, 17 covariates", "Entropy balancing, 17 covariates", "ebal weights, FULL: weighted, exposure only [PRIMARY]"),
        ("Entropy balancing + covariates in outcome model", "Entropy balancing + covariates in outcome model", "ebal weights, FULL: doubly robust (weights + covariates)"), ("CBPS weights", "CBPS weights (robust interval)", "cbps weights, FULL: weighted, exposure only")]
def gb(rg, a): r = B[(B.regime == rg) & (B.analysis == a)]; return None if (not len(r) or pd.isna(r.iloc[0].est)) else (r.iloc[0].est, r.iloc[0].lo, r.iloc[0].hi, r.iloc[0].p)
def g37(a): r = m[(m.outcome == "occupancy") & (m.analysis == a)].iloc[0]; lo, hi = (r.boot_lo, r.boot_hi) if a.startswith("cbps") else (r.lo, r.hi); return (r.est, lo, hi, r.p)
nL = int(B[B.regime == "L"].n.iloc[0]); nH = int(B[B.regime == "H"].n.iloc[0]); fig = plt.figure(figsize=(12.3, 2.75))
COLS = [("Low end: relapse hazard, monthly+\nintervals censored (HR; n = %d)" % nL, [gb("L", a) for _, a, _ in ROWS], LC, (0.6, 2.8), (1, 1.5, 2)), ("High end: seizure count, imputed\ndiary (ratio; n = %d)" % nH, [gb("H", a) for _, a, _ in ROWS], HC, (0.6, 2.8), (1, 1.5, 2)), ("Time with ongoing seizures\n(OR; n = 115; unchanged)", [g37(k) for _, _, k in ROWS], PRS, (0.6, 3.6), (1, 2, 3))]
for j, (ttl, vals, col, lim, tk) in enumerate(COLS):
    ax = fig.add_axes([0.305 + j * 0.235, 0.17, 0.095, 0.6]); ax.set_xscale("log"); ax.axvline(1, color="black", ls=":", lw=0.8)
    for i, v in enumerate(vals):
        if j == 0: ax.text(-3.15, i, ROWS[i][0], transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9.3, color=INK, weight="bold" if i == 2 else "normal")
        if v is None: ax.text(1.08, i, "weights did not converge", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=8.6, color="#777", style="italic"); continue
        e, lo, hi, p = v; sg = p < .05; ax.plot([max(lo, lim[0]), min(hi, lim[1])], [i, i], color=col, lw=1.7); ax.plot(e, i, "s", ms=6.5, color=col, mfc=col if sg else "white", mew=1.4); ax.text(1.08, i, f"{e:.2f} ({lo:.2f}-{hi:.2f})" + ("*" if sg else ""), transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=9, color=INK, weight="bold" if sg else "normal")
    ax.set_xlim(*lim); ax.set_xticks(tk); ax.set_xticklabels([str(t) for t in tk]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(len(ROWS) - 0.5, -0.5); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.tick_params(labelsize=8.6, length=2.5); ax.set_title(ttl, loc="left", fontsize=9.3, weight="bold", color=NAVY, pad=5, linespacing=1.1)
fig.savefig("/path/to/scratch/v32/f_balance_bracket.png", dpi=220); shutil.copy("/path/to/scratch/v32/f_balance_bracket.png", "/path/to/project/outputs/figures/fig_131_balance_bracket.png"); print("ok")
