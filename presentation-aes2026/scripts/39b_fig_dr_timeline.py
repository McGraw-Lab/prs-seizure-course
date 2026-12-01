"""Drug resistance over time in Models A and B, and the neutrophil-PRS effect within drug-resistant and other patients."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/immune_prs/"; F = "/path/to/project/outputs/figures/"
C = pd.read_csv(O + "39_curves.csv"); W = pd.read_csv(O + "39_windows.csv"); OB = pd.read_csv(O + "39_observed.csv"); BT = pd.read_csv(O + "39_beta_t.csv")
DRC, NDC = "#b2182b", "#2166ac"; col = lambda g: DRC if g.startswith("drug-resistant") else NDC
fig, ax = plt.subplots(3, 2, figsize=(7.2, 8.6)); fig.subplots_adjust(left=0.085, right=0.975, top=0.955, bottom=0.085, hspace=0.5, wspace=0.27)
def ttl(a, s): a.set_title(s, loc="left", fontsize=8, weight="bold")
# A: Model A by DR status
a = ax[0, 0]; d = C[(C.figure == "1 by DR status") & (C.model == "A")]
for (g, st), x in d.groupby(["group", "start"]):
    ls = "-" if st.startswith("seizure-free") else "--"; a.plot(x.t, x.est, color=col(g), ls=ls, lw=1.3); a.fill_between(x.t, x.lo, x.hi, color=col(g), alpha=0.12, lw=0)
for dr, x in OB.groupby("dr"): a.plot(x.yr + 0.5, x.prop_ongoing, "o", ms=3, color=DRC if dr == 1 else NDC, mfc="white", mew=0.8)
a.set_xlim(0, 8); a.set_ylim(0, 1); a.set_xlabel("Years of follow-up"); a.set_ylabel("Probability of ongoing seizures"); ttl(a, "A  Visit states, by drug resistance")
h = [plt.Line2D([], [], color=DRC, lw=1.3, label="Drug-resistant"), plt.Line2D([], [], color=NDC, lw=1.3, label="Not drug-resistant"), plt.Line2D([], [], color="#444", lw=1.1, ls="-", label="Seizure-free at time 0"), plt.Line2D([], [], color="#444", lw=1.1, ls="--", label="Ongoing seizures at time 0"), plt.Line2D([], [], color="#444", marker="o", mfc="white", ls="", ms=3, label="Observed, by year")]
a.legend(handles=h, fontsize=5.6, frameon=False, loc="upper right", ncol=2, columnspacing=0.8, handlelength=1.6, bbox_to_anchor=(1.02, 1.03))
# B: Model B by DR status
b = ax[0, 1]; d = C[C.figure == "1 by DR status"]
for g, x in d[d.model == "B"].groupby("group"): b.step(x.t, x.est, where="post", color=col(g), lw=1.3); b.fill_between(x.t, x.lo, x.hi, step="post", color=col(g), alpha=0.12, lw=0)
for g, x in d[d.model == "B-KM"].groupby("group"): b.step(x.t, x.est, where="post", color=col(g), lw=0.7, ls=":")
b.set_xlim(0, 5); b.set_ylim(0, 1); b.set_xlabel("Years since last seizure"); b.set_ylabel("Probability of relapse"); ttl(b, "B  Relapse, by drug resistance")
b.legend(handles=[plt.Line2D([], [], color=DRC, lw=1.3, label="Drug-resistant"), plt.Line2D([], [], color=NDC, lw=1.3, label="Not drug-resistant"), plt.Line2D([], [], color="#444", lw=0.7, ls=":", label="Kaplan-Meier (unadjusted)")], fontsize=5.8, frameon=False, loc="lower right")
# C: Model A DR effect by follow-up window
c = ax[1, 0]; d = W[(W.model == "A") & (W.effect == "DR")]; wl = list(dict.fromkeys(d.window)); sc = [("relapse rate ratio", "#d95f02", "Relapse rate"), ("remission rate ratio", "#1b9e77", "Remission rate"), ("long-run odds ratio", "#444444", "Long-run odds of ongoing")]
for k, (s, cl, lab) in enumerate(sc):
    x = d[d.scale == s].set_index("window").loc[wl]; xs = np.arange(len(wl)) + (k - 1) * 0.2
    c.errorbar(xs, np.exp(x.beta), yerr=[np.exp(x.beta) - np.exp(x.beta - 1.96 * x.se), np.exp(x.beta + 1.96 * x.se) - np.exp(x.beta)], fmt="s", ms=3.5, color=cl, lw=1, label=lab)
c.set_yscale("log"); c.axhline(1, color="#777", ls=":", lw=0.7); c.set_xticks(range(len(wl))); c.set_xticklabels([w.replace(">= ", "≥ ") for w in wl]); c.set_yticks([0.1, 0.25, 0.5, 1, 2, 5, 15]); c.set_yticklabels(["0.1", "0.25", "0.5", "1", "2", "5", "15"]); c.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
c.set_xlabel("Follow-up window"); c.set_ylabel("Drug-resistant vs not, ratio (95% CI)"); c.legend(fontsize=5.8, frameon=False, loc="upper center", ncol=3, columnspacing=0.9, handletextpad=0.3, bbox_to_anchor=(0.5, 1.03)); c.set_ylim(0.08, 60); ttl(c, "C  Visit states: drug-resistance effect by window")
# D: Model B DR effect over time since last seizure
e = ax[1, 1]; e.plot(BT.time, np.exp(BT.beta), color="#444", lw=1.2); e.fill_between(BT.time, np.exp(BT.lo), np.exp(BT.hi), color="#444", alpha=0.13, lw=0)
d = W[(W.model == "B") & (W.effect == "DR")]; xm = [0.25, 0.75, 2.2]
e.errorbar(xm, np.exp(d.beta), yerr=[np.exp(d.beta) - np.exp(d.beta - 1.96 * d.se), np.exp(d.beta + 1.96 * d.se) - np.exp(d.beta)], fmt="s", ms=3.8, color=DRC, lw=1.1)
for x_, w_, hr in zip(xm, d.window, np.exp(d.beta)): e.text(x_, 3.9, f"{w_.replace('>= ', '≥ ')}\nHR {hr:.2f}", ha="center", va="bottom", fontsize=5.8, color=DRC)
e.set_xscale("log"); e.set_yscale("log"); e.axhline(1, color="#777", ls=":", lw=0.7); e.set_xticks([0.1, 0.25, 0.5, 1, 2, 5]); e.set_xticklabels(["0.1", "0.25", "0.5", "1", "2", "5"]); e.set_yticks([0.5, 1, 2, 4]); e.set_yticklabels(["0.5", "1", "2", "4"]); e.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); e.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
e.set_xlim(0.05, 5); e.set_ylim(0.4, 7); e.set_xlabel("Years since last seizure (log scale)"); e.set_ylabel("Relapse HR, drug-resistant vs not"); ttl(e, "D  Relapse: drug-resistance effect over time")
e.plot([], [], color="#444", lw=1.2, label="Smoothed (Schoenfeld residuals), 95% band"); e.plot([], [], "s", ms=3.8, color=DRC, label="Window estimate (95% CI)"); e.legend(fontsize=5.8, frameon=False, loc="lower left")
# E, F: PRS within groups
def prs_style(g): return dict(color=col(g), ls="-" if "+1" in g else "--", lw=1.3)
f_ = ax[2, 0]; d = C[(C.figure == "3 PRS within DR") & (C.model == "A") & C.start.str.startswith("seizure-free")]
for g, x in d.groupby("group"): f_.plot(x.t, x.est, **prs_style(g)); f_.fill_between(x.t, x.lo, x.hi, color=col(g), alpha=0.09, lw=0)
f_.set_xlim(0, 8); f_.set_ylim(0, 1); f_.set_xlabel("Years of follow-up, from a seizure-free visit"); f_.set_ylabel("Probability of ongoing seizures"); ttl(f_, "E  Visit states: neutrophil-count PRS")
g_ = ax[2, 1]; d = C[(C.figure == "3 PRS within DR") & (C.model == "B")]
for g, x in d.groupby("group"): g_.step(x.t, x.est, where="post", **prs_style(g)); g_.fill_between(x.t, x.lo, x.hi, step="post", color=col(g), alpha=0.09, lw=0)
g_.set_xlim(0, 5); g_.set_ylim(0, 1); g_.set_xlabel("Years since last seizure"); g_.set_ylabel("Probability of relapse"); ttl(g_, "F  Relapse: neutrophil-count PRS")
h = [plt.Line2D([], [], color=DRC, lw=1.3, label="Drug-resistant, PRS +1 SD"), plt.Line2D([], [], color=DRC, lw=1.3, ls="--", label="Drug-resistant, PRS −1 SD"), plt.Line2D([], [], color=NDC, lw=1.3, label="Not drug-resistant, PRS +1 SD"), plt.Line2D([], [], color=NDC, lw=1.3, ls="--", label="Not drug-resistant, PRS −1 SD")]
g_.legend(handles=h, fontsize=5.8, frameon=False, loc="lower right"); f_.legend(handles=h, fontsize=5.8, frameon=False, loc="upper left", ncol=2, columnspacing=0.8, bbox_to_anchor=(0, 1.03))
fig.text(0.5, 0.012, "Model-based curves with other covariates at reference values (no surgery, mean ancestry components);\nshaded bands are 95% intervals. None of these analyses was prespecified.", ha="center", fontsize=6, color="#444")
for ext in ("png", "pdf"): fig.savefig(F + f"fig_immune_dr_timeline.{ext}", dpi=300)
print("wrote", F + "fig_immune_dr_timeline.png")
