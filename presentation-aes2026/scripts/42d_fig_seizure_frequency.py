"""Seizure-frequency level and the neutrophil-count PRS."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
G = "/path/to/project/genetic_data/derived/"; O = "/path/to/project/outputs/"
F = pd.read_csv(G + "immune_prs/seizure_frequency_panel.csv", dtype={"record_id": str}); F = F[(F.genotyped == 1) & F.lev_main.notna()]; F = F[F.groupby("record_id").lev_main.transform("size") >= 2]
S = pd.read_csv(G + "immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id", "neutrophil_count.ldpred2_auto"]].rename(columns={"neutrophil_count.ldpred2_auto": "z"}); pat = pd.read_csv(G + "prs_corrected/trajectory/patient.csv", dtype={"record_id": str}); pat["dr"] = pat.severity4.isin([3, 4]).astype(int)
F = F.merge(S, on="record_id").merge(pat[["record_id", "dr"]], on="record_id"); pz = F.drop_duplicates("record_id"); lo, hi = pz.z.quantile([1 / 3, 2 / 3]); F["third"] = np.where(F.z <= lo, "Bottom", np.where(F.z >= hi, "Top", "Middle"))
sh = F.groupby(["dr", "third", "lev_main"]).size().unstack(fill_value=0); n = sh.sum(axis=1); npt = F.groupby(["dr", "third"]).record_id.nunique(); shp = sh.div(n, axis=0); out = shp.copy(); out["visits"] = n; out["patients"] = npt; out.reset_index().to_csv(O + "immune_prs/42d_level_shares.csv", index=False)
R = pd.read_csv(O + "immune_prs/42c_results.csv"); COL = ["#dfe9f3", "#fdd49e", "#fc8d59", "#d7301f", "#7f0000"]; LAB = ["Seizure-free or < 1/y", "1/y to < 1/mo", "1/mo to < 1/wk", "1/wk to < 1/d", "≥ 1/d"]
fig = plt.figure(figsize=(7.2, 3.9)); a = fig.add_axes([0.07, 0.2, 0.36, 0.66]); x = 0; xt = []; xl = []
for dr, dl in [(0, "Not drug-resistant"), (1, "Drug-resistant")]:
    for th in ["Bottom", "Middle", "Top"]:
        b = 0
        for k in range(5): v = shp.loc[(dr, th)].get(float(k), 0); a.bar(x, v, bottom=b, color=COL[k], width=0.8, edgecolor="white", lw=0.4); b += v
        a.text(x, 1.01, f"{int(npt.loc[(dr, th)])}", ha="center", va="bottom", fontsize=5.8, color="#555"); xt.append(x); xl.append(th); x += 1
    a.text(x - 2, -0.13, dl, ha="center", va="top", fontsize=7, weight="bold", transform=a.get_xaxis_transform()); x += 0.6
a.set_xticks(xt); a.set_xticklabels(xl, fontsize=6.5); a.set_ylim(0, 1); a.set_ylabel("Share of visits"); a.set_title("A  Seizure frequency by PRS third", loc="left", fontsize=8, weight="bold", pad=12); a.text(-0.55, 1.01, "n =", fontsize=5.8, color="#555", ha="right", va="bottom")
a.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=COL[k], label=LAB[k]) for k in range(4, -1, -1)], fontsize=5.8, frameon=False, loc="upper left", bbox_to_anchor=(1.0, 1.0))
b = fig.add_axes([0.72, 0.2, 0.15, 0.66]); ROWS = [("P", "PRS per SD (level, at mean follow-up)", "All patients (primary)", True), ("S1", "PRS per SD (level, at mean follow-up)", "Drug-resistant", False), ("S1b", "PRS per SD (level, at mean follow-up)", "Not drug-resistant", False), ("C1", "PRS per SD", "Any seizures vs none", False), ("C2", "PRS per SD", "Frequency, given seizures", False), ("V1", "PRS per SD (level, at mean follow-up)", "Frequency carried forward", False), ("V2", "PRS per SD (level, at mean follow-up)", "FBTC / FIA / FPA only", False), ("V5", "PRS per SD (level, at mean follow-up)", "Clinical covariates", False), ("V6_z_prscs", "PRS per SD (level, at mean follow-up)", "PRS-CS score", False), ("V6_z_lassosum", "PRS per SD (level, at mean follow-up)", "lassosum score", False)]
b.set_xscale("log"); b.axvline(1, color="#777", ls=":", lw=0.7)
for i, (rid, term, lab, prim) in enumerate(ROWS):
    r = R[(R.id == rid) & (R.term == term)].iloc[0]; e, l, h = np.exp(r.beta), np.exp(r.beta - 1.96 * r.se), np.exp(r.beta + 1.96 * r.se); col = "#b2182b" if prim else "#444"
    b.plot([l, h], [i, i], color=col, lw=1.2); b.plot(e, i, "s", ms=4, color=col, mfc=col if r.p < .05 else "white"); b.text(-0.08, i, lab, transform=b.get_yaxis_transform(), ha="right", va="center", fontsize=6.4, weight="bold" if prim else "normal"); b.text(1.06, i, f"{e:.2f} ({l:.2f}-{h:.2f})", transform=b.get_yaxis_transform(), ha="left", va="center", fontsize=6)
b.set_ylim(len(ROWS) - 0.5, -0.6); b.set_yticks([]); b.spines["left"].set_visible(False); b.set_xlim(0.55, 5); b.set_xticks([1, 2, 4]); b.set_xticklabels(["1", "2", "4"]); b.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); b.set_xlabel("OR per SD of PRS (95% CI)\nfor a higher frequency level"); b.set_title("B  Mixed-effects ordinal models", loc="left", fontsize=8, weight="bold", x=-1.75, pad=12)
fig.text(0.5, 0.012, "210 patients with at least 2 visits with a usable frequency (n = patients per bar). Filled markers, P < .05. Models adjust for drug resistance, ancestry components 1-2 and surgery.", ha="center", fontsize=5.9, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_seizure_frequency_prs.{ext}", dpi=300)
print(out.round(2).to_string())
