"""Figures for the neutrophil-count PRS lead.
Usage: python 19b_fig_neutrophil_survival.py [build]; with a build tag (e.g. v2) it reads 19<build>_*.csv and writes fig_immune_neutrophil_survival_<build> / fig_immune_neutrophil_km_headline_<build>; annotations come from 19<build>_summary.csv"""
import sys, pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = pathlib.Path("/path/to/project/outputs/immune_prs"); FIG = pathlib.Path("/path/to/project/outputs/figures"); BUILD = sys.argv[1] if len(sys.argv) > 1 else ""; PF = f"19{BUILD}_"; FS = f"_{BUILD}" if BUILD else ""
SM = pd.read_csv(O / f"{PF}summary.csv").set_index("item").value if (O / f"{PF}summary.csv").exists() else None
def v(k, f="{:.2f}"): return f.format(SM[k])
TC = {"T1 low": "#1a9850", "T2 mid": "#fdae61", "T3 high": "#d73027"}; TL = {"T1 low": "lowest tertile", "T2 mid": "middle tertile", "T3 high": "highest tertile"}
km = pd.read_csv(O / f"{PF}km.csv"); risk = pd.read_csv(O / f"{PF}km_risk.csv"); adj = pd.read_csv(O / f"{PF}adjusted.csv"); Q = pd.read_csv(O / f"{PF}quintiles.csv"); spl = pd.read_csv(O / f"{PF}spline.csv"); mcf = pd.read_csv(O / f"{PF}mcf.csv")
occ = pd.read_csv(O / f"{PF}occupancy.csv"); ofit = pd.read_csv(O / f"{PF}occupancy_fit.csv"); tn = pd.read_csv(O / f"{PF}traj_notes.csv"); tsz = pd.read_csv(O / f"{PF}traj_seizures.csv")
def step(ax, t, y, **kw): ax.step(np.r_[0, t], np.r_[1, y], where="post", **kw)
def km_panel(ax, xmax=3.0, risk_ax=None, title=True):
    for tert, d in km.groupby("tert"):
        d = d.sort_values("time"); step(ax, d.time, d.surv, color=TC[tert], lw=1.6, label=TL[tert]); ax.fill_between(np.r_[0, d.time], np.r_[1, d.lower], np.r_[1, d.upper], step="post", color=TC[tert], alpha=0.12, lw=0)
    ax.set_xlim(0, xmax); ax.set_ylim(0, 1); ax.set_xlabel("time since last seizure (years)"); ax.set_ylabel("probability still seizure-free")
    ax.legend(frameon=False, loc="upper right", title="neutrophil-count PRS", fontsize=7, title_fontsize=7)
    if title: ax.set_title("A  Seizure-free spells by PRS tertile (Kaplan–Meier)", loc="left", fontsize=8, weight="bold")
    ax.text(0.98, 0.60, f"adjusted HR vs lowest tertile\nmiddle {v('hr_t2')} ({v('lo_t2')}–{v('hi_t2')})\nhighest {v('hr_t3')} ({v('lo_t3')}–{v('hi_t3')})\nper SD {v('hr_sd')} ({v('lo_sd')}–{v('hi_sd')}), p {v('p_sd', '{:.1e}')}", transform=ax.transAxes, ha="right", va="top", fontsize=6.8, color="#333")
    if risk_ax is not None:
        times = [0, 0.5, 1, 2, 3]; risk_ax.set_xlim(0, xmax); risk_ax.set_ylim(-0.5, 2.5); risk_ax.axis("off")
        for i, tert in enumerate(["T1 low", "T2 mid", "T3 high"]):
            r = risk[risk.tert == tert].set_index("time"); risk_ax.text(-0.07, 2 - i, TL[tert].split()[0], transform=risk_ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5, color=TC[tert])
            for t in times: risk_ax.text(t, 2 - i, str(int(r.loc[t, "n_risk"])) if t in r.index else "", ha="center", va="center", fontsize=6.5)
        risk_ax.text(-0.07, 2.95, "spells at risk", transform=risk_ax.get_yaxis_transform(), ha="right", va="center", fontsize=6.5, weight="bold")
# ---------------------------------------------------------------- main figure
fig = plt.figure(figsize=(11.5, 8.2)); gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.45, wspace=0.38, left=0.085, right=0.985, top=0.91, bottom=0.07)
gA = gs[0, 0].subgridspec(2, 1, height_ratios=[5, 1.2], hspace=0.55); axA = fig.add_subplot(gA[0]); axAr = fig.add_subplot(gA[1]); km_panel(axA, risk_ax=axAr)
axB = fig.add_subplot(gs[0, 1])
for z, col, lab in [(-1.5, "#1a9850", "PRS −1.5 SD"), (0, "#fdae61", "PRS mean"), (1.5, "#d73027", "PRS +1.5 SD")]:
    d = adj[adj.z == z].sort_values("time"); step(axB, d.time, d.surv, color=col, lw=1.6, label=lab); axB.fill_between(np.r_[0, d.time], np.r_[1, d.lower], np.r_[1, d.upper], step="post", color=col, alpha=0.12, lw=0)
axB.set_xlim(0, 3); axB.set_ylim(0, 1); axB.set_xlabel("time since last seizure (years)"); axB.set_ylabel("adjusted probability still seizure-free"); axB.legend(frameon=False, fontsize=7); axB.set_title("B  Cox-adjusted curves (onset, PC1–2, surgery)", loc="left", fontsize=8, weight="bold")
axB.text(0.98, 0.5, f"1-year seizure-free: {v('surv1_lo')} / {v('surv1_mid')} / {v('surv1_hi')}\nmedian spell: {v('med_lo')} / {v('med_mid')} / {v('med_hi')} y", transform=axB.transAxes, ha="right", va="top", fontsize=6.8, color="#333")
axC = fig.add_subplot(gs[0, 2]); axC.fill_between(spl.z, np.exp(spl.loghr - 1.96 * spl.se), np.exp(spl.loghr + 1.96 * spl.se), color="#9ecae1", alpha=0.4, lw=0); axC.plot(spl.z, np.exp(spl.loghr), color="#2171b5", lw=1.4, label="penalised spline (df 3)")
Q = Q.sort_values("quint"); axC.errorbar(Q.z_mean, Q.hr, yerr=[Q.hr - Q.lo.fillna(Q.hr), Q.hi.fillna(Q.hr) - Q.hr], fmt="o", color="#08306b", ms=4, capsize=2, lw=1, label="quintile HR vs Q1")
for _, r in Q.iterrows(): axC.text(r.z_mean, (r.hi if pd.notna(r.hi) else r.hr) * 1.07, r.quint, ha="center", va="bottom", fontsize=6.3)
axC.set_yscale("log"); axC.set_ylim(0.6, 3.2); axC.set_yticks([0.7, 1, 1.5, 2, 3]); axC.set_yticklabels(["0.7", "1", "1.5", "2", "3"]); axC.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); axC.axhline(1, ls=":", color="#777", lw=0.7); axC.set_xlim(-2.5, 2.5)
axC.set_xlabel("neutrophil-count PRS (SD units)"); axC.set_ylabel("relapse hazard ratio"); axC.legend(frameon=False, fontsize=6.8, loc="upper left"); axC.set_title("C  Dose–response across the PRS range", loc="left", fontsize=8, weight="bold"); axC.text(0.98, 0.04, "quintiles of ~" + str(round(SM["n_pat"] / 5)) + " patients; " + " / ".join(str(int(SM[f"ev_Q{i}"])) for i in range(1, 6)) + " relapses", transform=axC.transAxes, ha="right", fontsize=6.3, color="#333")
axD = fig.add_subplot(gs[1, 0])
for tert, d in mcf.groupby("tert"):
    d = d.sort_values("time"); d = d[d.time <= 3.5]; axD.step(np.r_[0, d.time], np.r_[0, d.mcf], where="post", color=TC[tert], lw=1.6, label=TL[tert])
axD.set_xlim(0, 3.5); axD.set_xlabel("years from first usable note"); axD.set_ylabel("mean cumulative relapses per patient"); axD.legend(frameon=False, fontsize=7, loc="upper left"); axD.set_title("D  Mean cumulative relapses over follow-up", loc="left", fontsize=8, weight="bold"); axD.text(0.98, 0.04, "curves cut at 3.5 y where follow-up thins", transform=axD.transAxes, ha="right", fontsize=6.3, color="#333")
axE = fig.add_subplot(gs[1, 1]); d = occ[occ.dr == 1]; axE.scatter(d.z, d.frac_O, s=8 + 14 * np.sqrt(d.fu), c=[TC[t] for t in d.tert], alpha=0.55, lw=0)
f1 = ofit[ofit.dr == 1]; axE.plot(f1.z, f1.fit, color="#08306b", lw=1.4); axE.fill_between(f1.z, f1.lo, f1.hi, color="#08306b", alpha=0.12, lw=0)
for tert, g in d.groupby("tert"): m = np.average(g.frac_O, weights=g.fu); axE.hlines(m, g.z.min(), g.z.max(), color=TC[tert], lw=2.2, alpha=0.9)
axE.set_xlim(-2.8, 3); axE.set_ylim(-0.02, 1.02); axE.set_xlabel("neutrophil-count PRS (SD units)"); axE.set_ylabel("fraction of follow-up with ongoing seizures"); axE.set_title("E  Time spent with ongoing seizures (DR, n 122)", loc="left", fontsize=8, weight="bold")
axE.text(0.02, 0.04, f"follow-up-weighted tertile means {v('occ_t1')} / {v('occ_t2')} / {v('occ_t3')}\nOR per SD 1.53 (1.20–1.95); marker size ∝ follow-up", transform=axE.transAxes, fontsize=6.6, color="#333")
axF = fig.add_subplot(gs[1, 2]); SC = {"S": "#1a9850", "O": "#d73027", "U": "#bbbbbb"}; ids = tn.drop_duplicates("display_id").sort_values(["grp", "z"], ascending=[False, True]); ymap = {}
for k, (_, r) in enumerate(ids.iterrows()):
    y = len(ids) - 1 - k - (0.6 if r.grp == "highest tertile" else 0); ymap[r.display_id] = y; notes = tn[tn.display_id == r.display_id].sort_values("t_years")
    for (t0, s0), t1 in zip(zip(notes.t_years, notes.state), list(notes.t_years[1:]) + [notes.t_years.iloc[-1]]):
        if t1 > t0: axF.add_patch(plt.Rectangle((t0, y - 0.32), t1 - t0, 0.64, color=SC.get(s0, "#bbbbbb"), lw=0))
    axF.scatter(notes.t_years, [y] * len(notes), marker="|", color="black", s=14, lw=0.6, zorder=3); s = tsz[tsz.display_id == r.display_id]; axF.scatter(s.t, [y + 0.42] * len(s), marker="v", color="#d73027", s=9, lw=0, zorder=4)
    axF.text(-0.1, y, f"{r.z:+.1f}", ha="right", va="center", fontsize=6.2)
axF.set_xlim(0, max(tn.t_years.max(), 6) + 0.2); axF.set_ylim(-1.3, len(ids)); axF.set_yticks([]); axF.spines["left"].set_visible(False); axF.set_xlabel("years from first usable note")
axF.text(-0.1, len(ids) - 0.4, "PRS (SD)", ha="right", va="center", fontsize=6.2, weight="bold"); n_lo = int((ids.grp == "lowest tertile").sum()); axF.text(0.5, len(ids) - 0.45, "lowest tertile", fontsize=6.8, weight="bold", color="#1a9850", va="bottom", ha="left", transform=axF.get_yaxis_transform()); axF.text(0.5, len(ids) - n_lo - 0.6 - 0.45, "highest tertile", fontsize=6.8, weight="bold", color="#d73027", va="bottom", ha="left", transform=axF.get_yaxis_transform())
axF.set_title("F  Representative patients\n(green seizure-free at note, red ongoing,\ngrey undocumented; ▾ dated seizure, | note)", loc="left", fontsize=7.5, weight="bold")
fig.suptitle(f"Neutrophil-count PRS and seizure dynamics in drug-resistant epilepsy (Model B, {int(SM['n_pat'])} patients, {int(SM['n_relapses'])} relapses" + (", corrected dates)" if BUILD else ")"), x=0.06, ha="left", fontsize=10, weight="bold")
fig.savefig(FIG / f"fig_immune_neutrophil_survival{FS}.png", dpi=300); fig.savefig(FIG / f"fig_immune_neutrophil_survival{FS}.pdf"); print("main written")
# ---------------------------------------------------------------- headline
fig = plt.figure(figsize=(5.2, 4.6)); g = fig.add_gridspec(2, 1, height_ratios=[5, 1.2], hspace=0.5, left=0.2, right=0.97, top=0.88, bottom=0.08); ax = fig.add_subplot(g[0]); axr = fig.add_subplot(g[1]); km_panel(ax, risk_ax=axr, title=False)
ax.set_title(f"Seizure-free spells by neutrophil-count PRS tertile\n(drug-resistant epilepsy, {int(SM['n_spells'])} spells, {int(SM['n_relapses'])} relapses)", loc="left", fontsize=8.5, weight="bold")
fig.savefig(FIG / f"fig_immune_neutrophil_km_headline{FS}.png", dpi=300); fig.savefig(FIG / f"fig_immune_neutrophil_km_headline{FS}.pdf"); print("headline written")
