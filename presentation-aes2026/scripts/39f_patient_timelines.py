"""Observed visit-state timelines for every patient in the four corner groups."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"], "font.size": 7, "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42})
G = "/path/to/project/genetic_data/derived/"; TR = G + "prs_corrected/trajectory/"; O = "/path/to/project/outputs/"
S = pd.read_csv(G + "immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id", "neutrophil_count.ldpred2_auto"]].rename(columns={"neutrophil_count.ldpred2_auto": "z"})
pat = pd.read_csv(TR + "patient.csv", dtype={"record_id": str}); pat = pat[(pat.parse_fail == 0) & pat.prs_z.notna() & (pat.ilae3_overlap == 0) & (pat.n_usable >= 2) & pat.record_id.isin(S.record_id)].copy(); pat["dr"] = pat.severity4.isin([3, 4]).astype(int); pat = pat.merge(S, on="record_id")
pan = pd.read_csv(TR + "panel_long.csv", dtype={"record_id": str}); pan = pan[pan.record_id.isin(pat.record_id)].sort_values(["record_id", "t_years"]).drop_duplicates(["record_id", "t_years"]); pan["tt"] = pan.t_years - pan.groupby("record_id").t_years.transform("min")
lo, hi = pat.z.quantile([1 / 3, 2 / 3]); pat["third"] = np.where(pat.z <= lo, "low", np.where(pat.z >= hi, "high", "mid")); print(f"Model A patients {len(pat)} (DR {int(pat.dr.sum())}); PRS thirds cut at {lo:.2f} and {hi:.2f} SD")
SF, ON = "#2166ac", "#b2182b"; TMAX = 8; groups = [(0, "low", "Not drug-resistant, PRS bottom third"), (0, "high", "Not drug-resistant, PRS top third"), (1, "low", "Drug-resistant, PRS bottom third"), (1, "high", "Drug-resistant, PRS top third")]
fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.4), sharex=True, gridspec_kw={"height_ratios": [28, 44]}); fig.subplots_adjust(left=0.03, right=0.985, top=0.9, bottom=0.085, hspace=0.24, wspace=0.07); rows = []
for ax, (dr, th, title) in zip(axs.ravel(), groups):
    ids = pat[(pat.dr == dr) & (pat.third == th)].record_id; d = pan[pan.record_id.isin(ids) & pan.state.isin(["S", "O"])]; n_so = n_os = 0; t_s = t_o = 0.0; seq = []
    for rid, x in d.groupby("record_id"):
        t = x.tt.values; s = x.state.values; seq.append((np.mean(s == "O"), t, s))
        for i in range(len(t) - 1):
            g = t[i + 1] - t[i]
            if s[i] == "S": t_s += g; n_so += s[i + 1] == "O"
            else: t_o += g; n_os += s[i + 1] == "S"
    seq.sort(key=lambda q: (q[0], len(q[1])))
    for y, (_, t, s) in enumerate(seq):
        for i in range(len(t) - 1):
            a, b = min(t[i], TMAX), min(t[i + 1], TMAX)
            if a >= TMAX: break
            if s[i] == s[i + 1]: ax.plot([a, b], [y, y], color=SF if s[i] == "S" else ON, lw=2.3, solid_capstyle="butt", alpha=0.85)
            else: m = (a + b) / 2; ax.plot([a, m], [y, y], color=SF if s[i] == "S" else ON, lw=2.3, solid_capstyle="butt", alpha=0.85); ax.plot([m, b], [y, y], color=SF if s[i + 1] == "S" else ON, lw=2.3, solid_capstyle="butt", alpha=0.85)
        k = t <= TMAX; ax.scatter(t[k], np.full(k.sum(), y), marker="|", s=9, lw=0.5, color="#222", zorder=3)
    npt = len(seq); nv = len(d); po = (d.state == "O").mean(); r_so = n_so / t_s if t_s > 0 else np.nan; r_os = n_os / t_o if t_o > 0 else np.nan
    ax.set_ylim(-1, 28 if dr == 0 else 44); ax.set_yticks([]); ax.spines["left"].set_visible(False); ax.set_xlim(0, TMAX)
    ax.set_title(f"{npt} patients · ongoing seizures at {100 * po:.0f}% of {nv} dated visits\nRelapses {r_so:.2f} per seizure-free year · remissions {r_os:.2f} per year with seizures", loc="left", fontsize=6.3, linespacing=1.35, pad=4); ax.text(0, 1.0, title, transform=ax.transAxes, fontsize=7.6, weight="bold", va="bottom", ha="left", bbox=dict(fc="white", ec="none", pad=0), zorder=0).set_y(1.0 + (0.135 if dr == 0 else 0.086))
    rows.append(dict(group=title, patients=npt, dated_visits=nv, prop_visits_ongoing=round(po, 3), changes_S_to_O=int(n_so), years_starting_seizure_free=round(t_s, 1), relapses_per_seizure_free_year=round(r_so, 3), changes_O_to_S=int(n_os), years_starting_ongoing=round(t_o, 1), remissions_per_year_with_seizures=round(r_os, 3)))
for ax in axs[1]: ax.set_xlabel("Years since first note")
h = [plt.Line2D([], [], color=SF, lw=3, label="Seizure-free"), plt.Line2D([], [], color=ON, lw=3, label="Ongoing seizures"), plt.Line2D([], [], color="#222", marker="|", ls="", ms=5, label="Dated visit")]
fig.legend(handles=h, loc="upper center", ncol=3, frameon=False, fontsize=7, bbox_to_anchor=(0.5, 0.995))
fig.text(0.5, 0.012, "One row per patient; every patient in the outer thirds of the PRS is shown, sorted by the share of visits with ongoing seizures.\nBetween two visits with different states the change is drawn at the midpoint. Rates are crude counts from consecutive dated visits.", ha="center", fontsize=6, color="#444")
for ext in ("png", "pdf"): fig.savefig(O + f"figures/fig_immune_prs_dr_patient_timelines.{ext}", dpi=300)
R = pd.DataFrame(rows); R.to_csv(O + "immune_prs/39f_group_summary.csv", index=False); pd.set_option("display.width", 250); print(R.to_string(index=False))
