"""Cumulative probability of completing 12 seizure-free months after a newly started ASM (descriptive;)."""
import pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = "/path/to/project/outputs/"; C = pd.read_csv(O + "immune_prs/41c_curves.csv"); fig, axs = plt.subplots(1, 2, figsize=(7.2, 3.1), sharey=True); fig.subplots_adjust(left=0.08, right=0.98, top=0.88, bottom=0.2, wspace=0.08)
COL = {"PRS below median": "#2166ac", "PRS above median": "#b2182b", "not drug-resistant": "#2166ac", "drug-resistant": "#b2182b"}
for ax, (i, ttl) in zip(axs, [("A", "A  By neutrophil-count PRS"), ("B", "B  By drug resistance")]):
    d = C[C.id == i]
    for (g, v), x in d.groupby(["group", "version"]):
        x = pd.concat([x, pd.DataFrame({"t": [24], "ci": [x.ci.iloc[-1]]})]); ax.step(x.t, x.ci, where="post", color=COL[g], lw=1.5 if v != "unweighted" else 0.9, ls="-" if v != "unweighted" else "--")
    for g, x in d[d.version != "unweighted"].groupby("group"): ax.text(24.2, x.ci.iloc[-1], f"{x.ci.iloc[-1]:.2f}", color=COL[g], fontsize=6.5, va="center")
    ax.axvspan(0, 12, color="#eee", lw=0, zorder=0); ax.text(6, 0.93, "no event possible\nbefore 12 months", ha="center", va="top", fontsize=5.8, color="#777")
    ax.set_xlim(0, 26); ax.set_ylim(0, 1); ax.set_xticks([0, 6, 12, 18, 24]); ax.set_xlabel("Months since the new ASM was started"); ax.set_title(ttl, loc="left", fontsize=8, weight="bold")
    h = [plt.Line2D([], [], color=COL[g], lw=1.5, label=f"{g[0].upper() + g[1:]} ({int(d[d.group == g].n.iloc[0])} episodes)") for g in dict.fromkeys(d.group)] + [plt.Line2D([], [], color="#444", lw=1.5, label="Weighted"), plt.Line2D([], [], color="#444", lw=0.9, ls="--", label="Unweighted")]
    ax.legend(handles=h, fontsize=5.8, frameon=False, loc="upper left", bbox_to_anchor=(0.47, 1.03))
axs[0].set_ylabel("Cumulative probability of\n12-month seizure freedom")
fig.text(0.5, 0.015, "89 of 92 eligible new-ASM episodes (complete covariates) in patients with ongoing seizures at the start; 12 events. Descriptive only: too few events for a test (prespecified rule).", ha="center", fontsize=6, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_new_asm_response.{ext}", dpi=300)
print("ok")
