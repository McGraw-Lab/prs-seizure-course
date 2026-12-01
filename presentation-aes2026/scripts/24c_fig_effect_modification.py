"""Forest of the neutrophil-count PRS effect by subgroup (24)."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
R = pd.read_csv("/path/to/project/outputs/immune_prs/24_effect_modification.csv")
OUTC = [("Model B relapse HR", "A  Relapse hazard (Model B)", "HR per SD"), ("Model A stationary odds", "B  Long-run burden (Model A)", "stationary odds per SD"), ("fraction of follow-up ongoing", "C  Time with ongoing seizures", "OR per SD")]
# (group label, [(row label, {outcome: modifier key})], {outcome: interaction key})
G = [("Drug resistance", [("drug-resistant", {"Model B relapse HR": "drug-resistant", "Model A stationary odds": "drug-resistant", "fraction of follow-up ongoing": "drug-resistant"}),
                          ("not drug-resistant", {"Model B relapse HR": "not drug-resistant", "Model A stationary odds": "not drug-resistant", "fraction of follow-up ongoing": "not drug-resistant"})],
      {"Model B relapse HR": "INTERACTION score x DR", "Model A stationary odds": "INTERACTION score x DR", "fraction of follow-up ongoing": "INTERACTION score x DR"}),
     ("MRI (drug-resistant)", [("lesional", {"Model B relapse HR": "DR: lesional (HS or other lesion)", "Model A stationary odds": "DR: lesional", "fraction of follow-up ongoing": "DR: lesional = 1"}),
                               ("non-lesional", {"Model B relapse HR": "DR: non-lesional (normal or nonspecific MRI)", "Model A stationary odds": "DR: non-lesional", "fraction of follow-up ongoing": "DR: lesional = 0"})],
      {"Model B relapse HR": "INTERACTION DR: score x lesional", "Model A stationary odds": "INTERACTION DR: score x lesional", "fraction of follow-up ongoing": "INTERACTION DR: score x lesional"}),
     ("Resection (drug-resistant)", [("ever resected", {"Model B relapse HR": "DR: ever resected", "Model A stationary odds": "DR: ever resected", "fraction of follow-up ongoing": "DR: resected = 1"}),
                                     ("never resected", {"Model B relapse HR": "DR: never resected", "Model A stationary odds": "DR: never resected", "fraction of follow-up ongoing": "DR: resected = 0"})],
      {"Model B relapse HR": "INTERACTION DR: score x ever resected", "Model A stationary odds": "INTERACTION DR: score x ever resected", "fraction of follow-up ongoing": "INTERACTION DR: score x resected"}),
     ("Sex (drug-resistant)", [("female", {"Model B relapse HR": "DR: female", "Model A stationary odds": "DR: female", "fraction of follow-up ongoing": "DR: female = 1"}),
                               ("male", {"Model B relapse HR": "DR: male", "Model A stationary odds": "DR: male", "fraction of follow-up ongoing": "DR: female = 0"})],
      {"Model B relapse HR": "INTERACTION DR: score x female", "Model A stationary odds": "INTERACTION DR: score x female", "fraction of follow-up ongoing": "INTERACTION DR: score x female"}),
     ("Onset age (drug-resistant)", [("onset < 18", {"Model B relapse HR": "DR: onset < 18", "fraction of follow-up ongoing": "DR: onset_young = 1"}),
                                     ("onset ≥ 18", {"Model B relapse HR": "DR: onset >= 18", "fraction of follow-up ongoing": "DR: onset_young = 0"})],
      {"Model B relapse HR": "INTERACTION DR: score x onset<18", "fraction of follow-up ongoing": "INTERACTION DR: score x onset_young"})]
rows = []
for g, items, inter in G:
    rows.append(("H", g, inter))
    for lab, keys in items: rows.append(("R", lab, keys))
n = len(rows); fig, axes = plt.subplots(1, 3, figsize=(10.5, 0.3 * n + 1.4), sharey=True, gridspec_kw=dict(left=0.17, right=0.96, top=0.86, bottom=0.1, wspace=0.2))
for j, (oc, title, xl) in enumerate(OUTC):
    ax = axes[j]; D = R[R.outcome == oc].set_index("modifier")
    for i, (kind, lab, keys) in enumerate(rows):
        y = n - 1 - i
        if kind == "H":
            ax.axhspan(y - 0.5, y + 0.5, color="#f3f3f3", lw=0, zorder=0)
            if j == 0: ax.text(-0.02, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7.2, weight="bold")
            if oc in keys and keys[oc] in D.index: ax.text(0.98, y, f"interaction p {D.loc[keys[oc], 'p']:.2f}", transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.4, color="#555")
            continue
        if j == 0: ax.text(-0.02, y, lab, transform=ax.get_yaxis_transform(), ha="right", va="center", fontsize=7)
        if oc not in keys or keys[oc] not in D.index: continue
        r = D.loc[keys[oc]]; col = "#d73027" if r.p < .05 else "#fc8d59"; ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.2); ax.plot(r.est, y, "s", color=col, ms=4, mfc=col if r.p < .05 else "white")
        ax.text(1.01, y, f"{r.est:.2f}", transform=ax.get_yaxis_transform(), ha="left", va="center", fontsize=6.3, color="#333", clip_on=False)
    ax.set_xscale("log"); ax.set_xlim(0.7, 3.6); ax.set_xticks([0.8, 1, 1.5, 2, 3]); ax.set_xticklabels(["0.8", "1", "1.5", "2", "3"]); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); ax.axvline(1, ls=":", color="#777", lw=0.7)
    ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_ylim(-0.6, n - 0.4); ax.set_xlabel(xl); ax.set_title(title, loc="left", fontsize=8, weight="bold")
fig.suptitle("Neutrophil-count PRS effect by subgroup (filled: p < .05 within subgroup; no interaction test reaches p < .05)", x=0.17, ha="left", fontsize=9, weight="bold")
fig.savefig("/path/to/project/outputs/figures/fig_immune_neutrophil_subgroups.png", dpi=300); fig.savefig("/path/to/project/outputs/figures/fig_immune_neutrophil_subgroups.pdf"); print("written")
