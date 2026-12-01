"""Model A (visit-report CTMC) figure for the neutrophil-count PRS lead."""
import pathlib, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7.5, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
O = pathlib.Path("/path/to/project/outputs/immune_prs"); FIG = pathlib.Path("/path/to/project/outputs/figures")
TP = pd.read_csv(O / "20_transprob.csv"); ST = pd.read_csv(O / "20_stationary.csv"); E = pd.read_csv(O / "20_empirical.csv"); OT = pd.read_csv(O / "20_occupancy_time.csv"); F = pd.read_csv(O / "20_forest.csv")
ZC = {-1.5: ("#1a9850", "PRS −1.5 SD"), 0.0: ("#fdae61", "PRS mean"), 1.5: ("#d73027", "PRS +1.5 SD")}; TC = {"T1 low": "#1a9850", "T2 mid": "#fdae61", "T3 high": "#d73027"}; TL = {"T1 low": "lowest", "T2 mid": "middle", "T3 high": "highest"}
def at1(z, col): r = TP[(np.isclose(TP.z, z)) & (np.isclose(TP.t, 1))].iloc[0]; return r[col], r[col + "_lo"], r[col + "_hi"]
def tp_panel(ax, col, title, ylab, loc):
    for z, (c, lab) in ZC.items():
        d = TP[np.isclose(TP.z, z)]; ax.plot(d.t, d[col], color=c, lw=1.7, label=lab); ax.fill_between(d.t, d[col + "_lo"], d[col + "_hi"], color=c, alpha=0.13, lw=0)
    ax.axvline(1, ls=":", color="#999", lw=0.7); ax.set_xlim(0, 3); ax.set_ylim(0, 1); ax.set_xlabel("years from a visit"); ax.set_ylabel(ylab); ax.set_title(title, loc="left", fontsize=8, weight="bold"); ax.legend(frameon=False, fontsize=7, loc=loc)
    v = [at1(z, col) for z in (-1.5, 0, 1.5)]; return v
def main_fig():
    fig = plt.figure(figsize=(11.5, 8.4)); gs = fig.add_gridspec(2, 3, hspace=0.48, wspace=0.36, left=0.065, right=0.985, top=0.9, bottom=0.1)
    axA = fig.add_subplot(gs[0, 0]); v = tp_panel(axA, "p_SO", "A  Relapse: seizure-free now → ongoing later", "P(ongoing seizures at t | seizure-free at visit)", "upper left")
    axA.text(0.98, 0.05, "at 1 year: " + " / ".join(f"{x[0]:.2f}" for x in v) + "\n(PRS −1.5 / mean / +1.5 SD)", transform=axA.transAxes, ha="right", fontsize=6.7, color="#333")
    axB = fig.add_subplot(gs[0, 1]); v = tp_panel(axB, "p_OS", "B  Remission: ongoing now → seizure-free later", "P(seizure-free at t | ongoing at visit)", "upper left")
    axB.text(0.98, 0.05, "at 1 year: " + " / ".join(f"{x[0]:.2f}" for x in v) + "\n(PRS −1.5 / mean / +1.5 SD)", transform=axB.transAxes, ha="right", fontsize=6.7, color="#333")
    axC = fig.add_subplot(gs[0, 2]); axC.fill_between(ST.z, ST.lo, ST.hi, color="#08306b", alpha=0.13, lw=0); axC.plot(ST.z, ST.pi_O, color="#08306b", lw=1.7)
    for z, (c, _) in ZC.items(): y = np.interp(z, ST.z, ST.pi_O); axC.plot(z, y, "o", color=c, ms=6, zorder=3); axC.text(z, y + 0.06, f"{y:.2f}", ha="center", fontsize=6.8)
    axC.set_xlim(-2.5, 2.5); axC.set_ylim(0, 1); axC.set_xlabel("neutrophil-count PRS (SD units)"); axC.set_ylabel("long-run fraction of time with ongoing seizures"); axC.set_title("C  Model-implied long-run seizure burden", loc="left", fontsize=8, weight="bold")
    s = F[(F.method == "ldpred2_auto") & (F.model == "plain CTMC, DR only") & (F.term == "stationary odds of ongoing")].iloc[0]; axC.text(0.98, 0.05, f"stationary odds per SD {s.hr:.2f} ({s.lo:.2f}–{s.hi:.2f})", transform=axC.transAxes, ha="right", fontsize=6.7, color="#333")
    axD = fig.add_subplot(gs[1, 0]); x = np.arange(len(E)); w = 0.36
    def wil(k, n): p = k / n; z = 1.96; c = (p + z * z / (2 * n)) / (1 + z * z / n); h = z * np.sqrt(p * (1 - p) / n + z * z / (4 * n * n)) / (1 + z * z / n); return p, c - h, c + h
    for j, (k1, k2, lab, off) in enumerate([("SO", "SS", "relapse S→O", -w / 2), ("OS", "OO", "remission O→S", w / 2)]):
        st = [wil(r[k1], r[k1] + r[k2]) for _, r in E.iterrows()]; pv = np.array([t[0] for t in st]); lo = np.array([t[1] for t in st]); hi = np.array([t[2] for t in st])
        axD.bar(x + off, pv, w * 0.92, color=[TC[t] for t in E.tert], alpha=0.85 if j == 0 else 0.35, edgecolor=[TC[t] for t in E.tert], lw=1.0, hatch=None if j == 0 else "////")
        axD.errorbar(x + off, pv, yerr=[pv - lo, hi - pv], fmt="none", color="#333", lw=0.8, capsize=2)
        for i, r in E.iterrows(): axD.text(i + off, hi[i] + 0.015, f"{int(r[k1])}/{int(r[k1] + r[k2])}", ha="center", fontsize=6)
    axD.set_xticks(x); axD.set_xticklabels([f"{TL[t]}\ntertile" for t in E.tert]); axD.set_ylabel("share of between-note intervals that change state"); axD.set_title("D  Observed state changes between visits (DR)", loc="left", fontsize=8, weight="bold")
    from matplotlib.patches import Patch
    axD.legend(handles=[Patch(fc="#888", label="seizure-free → ongoing"), Patch(fc="#ddd", hatch="////", ec="#888", label="ongoing → seizure-free")], frameon=False, fontsize=6.5, loc="upper center", ncol=2); axD.set_ylim(0, 0.52)
    axE = fig.add_subplot(gs[1, 1]); bins = list(OT.bin.unique()); xb = np.arange(len(bins))
    for k, (t, d) in enumerate(OT.groupby("tert")):
        d = d.set_index("bin").reindex(bins); dx = (k - 1) * 0.08; axE.errorbar(xb + dx, d.prop_O, yerr=[d.prop_O - d.lo, d.hi - d.prop_O], color=TC[t], marker="o", ms=4, lw=1.4, capsize=2, label=f"{TL[t]} tertile")
    axE.set_xticks(xb); axE.set_xticklabels([f"{b} y" for b in bins]); axE.set_ylim(0, 1); axE.set_xlabel("time since first usable note"); axE.set_ylabel("share of notes reporting ongoing seizures"); axE.legend(frameon=False, fontsize=7, loc="lower left"); axE.set_title("E  Ongoing seizures at visits over follow-up (DR)", loc="left", fontsize=8, weight="bold")
    axF = fig.add_subplot(gs[1, 2]); models = ["plain CTMC, all (+ DR)", "plain CTMC, DR only", "mixed random-intercept CTMC, all", "HMM, estimated misclassification, all"]; ML = {"plain CTMC, all (+ DR)": "plain, all", "plain CTMC, DR only": "plain, DR", "mixed random-intercept CTMC, all": "mixed, all", "HMM, estimated misclassification, all": "HMM, all"}
    terms = ["relapse S→O", "remission O→S", "stationary odds"]; MC = {"ldpred2_auto": ("#08306b", "LDpred2-auto"), "prscs": ("#2171b5", "PRS-CS"), "lassosum": ("#6baed6", "lassosum")}; F["term2"] = F.term.str.replace("stationary odds of ongoing", "stationary odds").str.replace("->", "→")
    y = 0; yt, yl = [], []
    for term in terms:
        axF.text(0.0, -y, term, transform=axF.get_yaxis_transform(), fontsize=6.9, weight="bold", va="center", ha="left"); y += 0.9
        for m_ in models:
            for j, (meth, (c, lab)) in enumerate(MC.items()):
                r = F[(F.model == m_) & (F.term2 == term) & (F.method == meth)]
                if not len(r): continue
                r = r.iloc[0]; yy = -y - 0.22 * (j - 1); axF.plot([max(r.lo, 0.3), min(r.hi, 4)], [yy, yy], color=c, lw=1); axF.plot(min(max(r.hr, 0.3), 4), yy, "o", color=c, ms=3, label=lab if (term == terms[0] and m_ == models[0]) else None)
            yt.append(-y); yl.append(ML[m_]); y += 1
        y += 0.4
    axF.set_xscale("log"); axF.set_xlim(0.3, 4); axF.set_xticks([0.5, 1, 2, 4]); axF.set_xticklabels(["0.5", "1", "2", "4"]); axF.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter()); axF.axvline(1, ls=":", color="#777", lw=0.7)
    axF.set_yticks(yt); axF.set_yticklabels(yl, fontsize=6.5); axF.tick_params(axis="y", length=0); axF.spines["left"].set_visible(False); axF.set_xlabel("per-SD ratio (HR or odds ratio)", labelpad=1); axF.legend(frameon=False, fontsize=6.5, loc="upper center", bbox_to_anchor=(0.45, -0.13), ncol=3, handletextpad=0.3, columnspacing=1.0); axF.set_title("F  Across models and weight methods", loc="left", fontsize=8, weight="bold")
    fig.suptitle("Neutrophil-count polygenic score and visit-reported seizure status (Model A, two-state continuous-time Markov model)", x=0.065, ha="left", fontsize=10, weight="bold")
    fig.text(0.065, 0.935, "A–C: drug-resistant patients, plain CTMC adjusted for PC1–2 and surgery, 95 % parametric bands. D–E: crude observed data, drug-resistant patients. F: all models per SD of score.", fontsize=7, color="#444")
    fig.savefig(FIG / "fig_immune_neutrophil_modelA.png", dpi=300); fig.savefig(FIG / "fig_immune_neutrophil_modelA.pdf"); print("main written")
def headline():
    fig, axs = plt.subplots(1, 2, figsize=(8.4, 3.9), gridspec_kw=dict(left=0.08, right=0.98, top=0.8, bottom=0.14, wspace=0.28))
    for ax, col, title, yl in [(axs[0], "p_SO", "Relapse from a seizure-free visit", "P(ongoing seizures at t)"), (axs[1], "p_OS", "Remission from an ongoing visit", "P(seizure-free at t)")]:
        v = tp_panel(ax, col, title, yl, "upper left"); ax.text(0.98, 0.05, "at 1 year: " + " / ".join(f"{x[0]:.2f}" for x in v), transform=ax.transAxes, ha="right", fontsize=7, color="#333")
    fig.suptitle("Neutrophil-count PRS and visit-to-visit seizure status in drug-resistant epilepsy (Model A)", x=0.08, ha="left", fontsize=9.5, weight="bold")
    fig.savefig(FIG / "fig_immune_neutrophil_modelA_headline.png", dpi=300); fig.savefig(FIG / "fig_immune_neutrophil_modelA_headline.pdf"); print("headline written")
main_fig(); headline()
