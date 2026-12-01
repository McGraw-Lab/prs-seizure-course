"""Forest figure for the covariate-balancing analysis of the neutrophil-count PRS (36, 36b)."""
import re, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; R = pd.read_csv(O + "36_estimates.csv"); lg = open(O + "36b_log.txt").read()
def b(o, lab):
    m = re.search(rf"{o}\s+{re.escape(lab)}\s+ESS\s+([\d.]+)\s+([\d.]+) \(([\d.]+)-([\d.]+)\) p ([\d.]+)", lg); return dict(est=float(m[2]), lo=float(m[3]), hi=float(m[4]), p=float(m[5]), ess=float(m[1]))
def r(o, a):
    x = R[(R.outcome == o) & (R.analysis == a)].iloc[0]; return dict(est=x.est, lo=x.lo, hi=x.hi, p=x.p, ess=x.ess)
ROWS = [("hdr", "Per SD of the score"), ("Paper model (base covariates)", lambda o: r(o, "paper model in these patients (base covariates)")), ("Regression adjustment, full set", lambda o: r(o, "regression adjustment, FULL set, no weights")),
        ("Entropy balancing, full set (primary)", lambda o: r(o, "ebal weights, FULL: weighted, exposure only [PRIMARY]")), ("  + covariates in outcome model", lambda o: r(o, "ebal weights, FULL: doubly robust (weights + covariates)")),
        ("CBPS weights, full set", lambda o: r(o, "cbps weights, FULL: weighted, exposure only")), ("Entropy balancing, reduced set", lambda o: r(o, "ebal weights, REDUCED: weighted, exposure only")),
        ("Full set without follow-up length,\nvisits and surgery (post hoc)", lambda o: b(o, "FULL minus fu_years, n_vis, surg_any")),
        ("hdr", "Top vs bottom third"), ("Unweighted", lambda o: r(o, "tertiles: unweighted")), ("Entropy balancing, reduced set", lambda o: r(o, "tertiles: ebal ATE weights, REDUCED")),
        ("1:1 matched, reduced set", lambda o: R[(R.outcome == o) & R.analysis.str.startswith("tertiles: 1:1 matched")].iloc[0][["est", "lo", "hi", "p", "ess"]].to_dict())]
fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw=dict(left=0.27, right=0.86, wspace=0.95, top=0.9, bottom=0.14)); RED = "#b2182b"
for ax, o, ttl, xl, tk in zip(axs, ["relapse", "occupancy"], ["A  Relapse hazard", "B  Time with ongoing seizures"], [(0.8, 2.0), (0.8, 6.0)], [[0.8, 1, 1.25, 1.5, 2], [1, 1.5, 2, 3, 5]]):
    ax.set_xscale("log"); ax.set_xlim(*xl); ax.set_ylim(len(ROWS) - 0.5, -0.7); ax.axvline(1, color="#777", ls=":", lw=0.7); ax.set_xticks(tk); ax.set_xticklabels([str(t) for t in tk]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    for i, row in enumerate(ROWS):
        if row[0] == "hdr":
            if o == "relapse": ax.text(-1.3, i, row[1], transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=7, weight="bold")
            continue
        e = row[1](o); sig = e["p"] < .05; ax.plot([e["lo"], min(e["hi"], xl[1])], [i, i], color=RED if sig else "#f4a582", lw=1.1); ax.plot(e["est"], i, "s", ms=3.8, color=RED if sig else "#f4a582", mfc=RED if sig else "white")
        ax.text(1.04, i, f"{e['est']:.2f} ({e['lo']:.2f}-{e['hi']:.2f})", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.2)
        if o == "relapse": ax.text(-1.27, i, row[0], transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.5)
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlabel("HR (95% CI)" if o == "relapse" else "OR (95% CI)"); ax.set_title(ttl, loc="left", fontsize=8, weight="bold")
fig.text(0.5, 0.012, "Drug-resistant patients. Filled markers: P < .05. Robust 95% CIs.", ha="center", fontsize=6.3, color="#444")
for ext in ("png", "pdf"): fig.savefig(f"/path/to/project/outputs/figures/fig_immune_neutrophil_ps.{ext}", dpi=300)
