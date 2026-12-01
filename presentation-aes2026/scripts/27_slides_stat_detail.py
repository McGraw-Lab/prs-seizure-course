"""16:9 slide figures with the statistical detail of Models A and B for the presentation."""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle, FancyArrowPatch
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 11, "pdf.fonttype": 42, "mathtext.fontset": "dejavusans", "axes.spines.top": False, "axes.spines.right": False})
OUT = pathlib.Path("/path/to/project/outputs/figures/slides"); OUT.mkdir(exist_ok=True); G = "/path/to/project/genetic_data/derived/prs_corrected/trajectory/"
GS, RO, INK, MUTED = "#1a9850", "#d73027", "#1f1f1f", "#555555"
def slide(title, subtitle):
    fig = plt.figure(figsize=(13.333, 7.5)); fig.text(0.04, 0.94, title, fontsize=24, weight="bold", color=INK, va="top"); fig.text(0.04, 0.875, subtitle, fontsize=13, color=MUTED, va="top"); return fig
def panel(fig, x, y, w, h, head, lines, fc="#f7f7f7", ec="#bdbdbd", fs=11.5, ls=1.55):
    ax = fig.add_axes([x, y, w, h]); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.add_patch(FancyBboxPatch((0, 0), 1, 1, boxstyle="round,pad=0.0,rounding_size=0.03", fc=fc, ec=ec, lw=1.0, transform=ax.transAxes))
    ax.text(0.03, 0.95, head, fontsize=13, weight="bold", va="top", color=INK); ax.text(0.03, 0.95 - 0.5 / (h * 7.5), lines, fontsize=fs, va="top", color=INK, linespacing=ls); return ax
# ---- data-derived aggregate: inter-visit gaps among usable notes, drug-resistant
pan = pd.read_csv(G + "panel_long.csv", dtype={"record_id": str}); pat = pd.read_csv(G + "patient.csv", dtype={"record_id": str})
dr = set(pat[pat.severity4.isin([3, 4])].record_id); u = pan[(pan.state != "U") & pan.record_id.isin(dr)].sort_values(["record_id", "t_years"]); gaps = u.groupby("record_id").t_years.diff().dropna(); gaps = gaps[gaps > 0]
gq = np.percentile(gaps, [25, 50, 75])
# =========================================================================================== slide A
fig = slide("Model A: visit-report continuous-time Markov model", "Latent seizure state between visits, observed only through what each note reports")
panel(fig, 0.04, 0.08, 0.47, 0.75, "Specification",
      "States  S (no seizures since last visit)  /  O (ongoing seizures)\n"
      r"Rates   $\log q_{SO} = \alpha_{SO} + \beta_{SO}\,\mathrm{PRS} + \gamma'_{SO}x$   (relapse)" "\n"
      r"            $\log q_{OS} = \alpha_{OS} + \beta_{OS}\,\mathrm{PRS} + \gamma'_{OS}x$   (remission)" "\n"
      "            x = ancestry PCs, surgery (time-varying), drug resistance\n"
      r"Transition  $P_{SO}(\Delta) = \pi_O\,(1 - e^{-\lambda\Delta})$,  $\lambda = q_{SO}+q_{OS}$" "\n"
      r"Likelihood  $\Pi_k\, P_{y_k y_{k+1}}(t_{k+1}-t_k)$, conditional on first state" "\n"
      "            undocumented visits are summed over, not imputed\n"
      "Estimation  maximum likelihood, Hessian standard errors\n"
      r"Burden  $\pi_O/(1-\pi_O) = q_{SO}/q_{OS}$  →  per SD: $\exp(\beta_{SO}-\beta_{OS})$" "\n"
      "Extensions  random intercepts on both rates (mixed);\n"
      "            misclassified reports (hidden Markov, error 6–12 %)\n"
      "Assumes  Markov sojourns; visit timing ignorable given history", fs=12.6, ls=1.75)
ax = fig.add_axes([0.58, 0.47, 0.38, 0.33]); t = np.linspace(0, 3, 300); piO = 0.64
for lam, lab, c in [(0.6, "slow switching (λ = 0.6 / y)", "#9ecae1"), (1.5, "λ = 1.5 / y", "#4292c6"), (5.0, "fast switching (λ = 5 / y)", "#08306b")]: ax.plot(t, piO * (1 - np.exp(-lam * t)), color=c, lw=2.2, label=lab)
ax.axhline(piO, color=RO, ls="--", lw=1.2); ax.text(2.98, piO + 0.03, r"stationary $\pi_O$", color=RO, ha="right", fontsize=10.5)
ax.axvspan(gq[0], gq[2], color="#fee08b", alpha=0.6, lw=0); ax.text((gq[0] + gq[2]) / 2, 0.735, f"typical gap between visits\n(IQR {gq[0]:.2f}–{gq[2]:.2f} y)", ha="center", fontsize=9.5, color=MUTED, va="center")
ax.set_xlabel("years since a seizure-free visit"); ax.set_ylabel("P(ongoing at next visit)"); ax.set_ylim(0, 0.8); ax.legend(frameon=False, fontsize=9.5, loc="lower right", bbox_to_anchor=(1.0, 0.18)); ax.set_title("Why we quote the burden, not the rate split", fontsize=12.5, weight="bold", loc="left")
panel(fig, 0.56, 0.08, 0.40, 0.3, "Reading",
      "Different speeds of switching with the same long-run\nburden give similar visit-to-visit data at typical gaps:\n"
      r"$\pi_O$ is well identified, $\lambda$ (and so the split" "\n"
      "into relapse vs remission) much less. Neutrophil PRS:\n"
      "stationary odds 1.79 per SD (DR); 1.41–2.05 in all\n12 model × method fits, while the split is model-dependent.", fc="#eef7ee", ec="#74c476", fs=10.8, ls=1.5)
fig.savefig(OUT / "slide_modelA_statistics.png", dpi=300); fig.savefig(OUT / "slide_modelA_statistics.pdf"); plt.close(fig)
# =========================================================================================== slide B
fig = slide("Model B: relapse hazard on the time since the last seizure", "Recurrent-event Cox model with the clock reset at every dated seizure")
panel(fig, 0.04, 0.08, 0.47, 0.75, "Specification",
      "Event    a newly dated seizure (later than any earlier date)\n"
      "Time     time since the last seizure (gap time, clock reset)\n"
      "Unit     seizure-free spell, counting-process (start, stop]\n"
      r"Model    $h_{ij}(t) = h_0(t)\,\exp(\beta\,\mathrm{PRS}_i + \gamma' x_{ij}(t))$" "\n"
      "             x = onset < 18, ancestry PCs, surgery (time-varying)\n"
      "Entry    first spell left-truncated at its clock value\n"
      "Exit      censored at the last usable note\n"
      "Stages   0–6 / 6–12 / ≥ 12 months are functions of t,\n"
      r"             absorbed by the free baseline $h_0(t)$" "\n"
      "Errors   sandwich, clustered by patient (marginal HR);\n"
      "             gamma frailty for the conditional HR\n"
      "Dates    corrected build; exactly dated seizures as sensitivity", fs=12.6, ls=1.75)
ax = fig.add_axes([0.6, 0.5, 0.36, 0.3]); W = [("0–6 months", 1.28, 1.13, 1.46, 218), ("6–12 months", 1.14, 0.93, 1.41, 115), ("≥ 12 months", 1.07, 0.93, 1.24, 107)]
for i, (lab, h, lo, hi, ev) in enumerate(W):
    ax.plot([lo, hi], [2 - i, 2 - i], color=RO, lw=2.2); ax.plot(h, 2 - i, "s", color=RO, ms=8); ax.text(h, 2 - i + 0.22, f"{h:.2f}", ha="center", fontsize=10.5, color=INK)
ax.axvline(1, ls=":", color="#777"); ax.axvline(1.19, ls="--", color="#999", lw=1); ax.text(1.21, 2.6, "all spells 1.19", ha="left", fontsize=9.5, color=MUTED)
ax.set_yticks([2, 1, 0]); ax.set_yticklabels([f"{w[0]}\n{w[4]} relapses" for w in W], fontsize=10.5); ax.set_xscale("log"); ax.set_xlim(0.85, 1.6); ax.set_xticks([0.9, 1, 1.2, 1.4]); ax.set_xticklabels(["0.9", "1", "1.2", "1.4"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.set_ylim(-0.6, 2.8)
ax.set_xlabel("HR per SD, by time since last seizure"); ax.set_title("Proportional hazards for the neutrophil PRS", fontsize=12.5, weight="bold", loc="left")
panel(fig, 0.56, 0.08, 0.40, 0.33, "Checks and caveats",
      "Schoenfeld test p .16; PRS × log(t) p .18: not rejected,\nbut the effect is concentrated early after a seizure\n(frailty selection or short-latency effect).\n"
      "Surgery violates PH (p < .001); stratifying on it: HR 1.19.\n"
      "Notes record only the most recent seizure: several seizures\nbetween visits count once, at the last date, so gaps are\noverstated and frequent seizers capped (attenuates).", fc="#fff7e6", ec="#fdae61", fs=10.6, ls=1.48)
fig.savefig(OUT / "slide_modelB_statistics.png", dpi=300); fig.savefig(OUT / "slide_modelB_statistics.pdf"); plt.close(fig)
# =========================================================================================== slide A vs B
fig = slide("Models A and B: complementary views of the same record", "Each covers the other's main weakness; both agree on more time with ongoing seizures")
rows = [("", "Model A  (visit states)", "Model B  (dated seizures)"),
        ("Uses", "every visit, including visits without a date", "dated seizures; exact event timing"),
        ("Estimand", "rates q_SO, q_OS; long-run fraction ongoing", "relapse hazard by time since last seizure"),
        ("Hazard shape", "constant (Markov, exponential sojourns)", "free baseline h0(t)"),
        ("Robust to", "date-extraction errors", "sparse or irregular visits"),
        ("Vulnerable to", "rate split weakly identified; misclassified reports", "date errors; several seizures counted once"),
        ("Neutrophil PRS (DR)", "relapse 1.45, remission 0.81; burden odds 1.79", "HR 1.19 (1.30 fully adjusted)"),
        ("Quote", "long-run burden (stationary odds)", "relapse HR per SD")]
ax = fig.add_axes([0.04, 0.08, 0.92, 0.74]); ax.set_xlim(0, 1); ax.set_ylim(0, len(rows)); ax.axis("off")
for i, (a, b, c) in enumerate(rows):
    y = len(rows) - 1 - i
    if i == 0: ax.add_patch(Rectangle((0, y + 0.05), 1, 0.9, fc="#eeeeee", ec="none"))
    elif i % 2 == 0: ax.add_patch(Rectangle((0, y + 0.05), 1, 0.9, fc="#fafafa", ec="none"))
    w = "bold" if i == 0 else "normal"; ax.text(0.01, y + 0.5, a, fontsize=13, weight="bold", va="center"); ax.text(0.22, y + 0.5, b, fontsize=13, weight=w, va="center", color=INK); ax.text(0.61, y + 0.5, c, fontsize=13, weight=w, va="center", color=INK)
fig.savefig(OUT / "slide_modelsAB_compared.png", dpi=300); fig.savefig(OUT / "slide_modelsAB_compared.pdf"); plt.close(fig); print("slides written; gap IQR", gq.round(2))
