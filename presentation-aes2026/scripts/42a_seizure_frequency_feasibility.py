"""Feasibility count for the seizure-frequency trajectory analysis."""
import json, glob, pathlib, collections, re, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data/derived"; TR = G / "prs_corrected/trajectory"; log = open(ROOT / "outputs/immune_prs/42a_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
mk = lambda n: "<5" if 0 < n < 5 else str(int(n))
CLASS = {"FBTC": "FBTC", "GTC": "FBTC", "FOIA": "FIA", "FOPA": "FPA", "focal": "focal, awareness not stated", "epileptic": "epileptic, class unclear", "other_epileptic": "epileptic, class unclear"}
NONEP = {"non_epileptic", "psychogenic", "syncope", "spells", "migraine"}
rows = []
for f in sorted(glob.glob("/path/to/notes_extraction/runs/full/patients/*/extraction.json")):
    rid = pathlib.Path(f).parent.name; j = json.load(open(f))
    for e in (j.get("encounters") or {}).values():
        if not isinstance(e, dict) or not e.get("note_dt"): continue
        for it in (e.get("seizure_types_documented") or []):
            if not isinstance(it, dict): continue
            t = str(it.get("type")); ep = bool(it.get("is_epileptic")) and t not in NONEP; fq = str(it.get("frequency")); m = re.match(r"([1-5]) - ", fq); rf = it.get("reported_frequency")
            rows.append(dict(record_id=rid, note_date=str(e["note_dt"])[:10], type=t, epileptic=ep, cls=(CLASS.get(t, "generalized-type or other") if ep else "excluded (non-epileptic)"), cat=int(m.group(1)) if m else np.nan, freq_raw=fq, has_reported=isinstance(rf, dict), since=str(it.get("seizures_since_last_visit"))))
R = pd.DataFrame(rows); pan = pd.read_csv(TR / "panel_long_lsd_v2.csv", dtype=str); pat = pd.read_csv(TR / "patient.csv", dtype={"record_id": str}); S = pd.read_csv(G / "immune_prs/scores_matrix.csv", dtype={"record_id": str}, usecols=["record_id"])
pat["dr"] = pat.severity4.isin([3, 4]).astype(int); geno = set(S.record_id)
L("=== 42a: seizure-frequency feasibility (descriptive). Type-level records", len(R), "in", R.record_id.nunique(), "patients;", R.note_date.nunique(), "distinct dates")
tm = R.groupby(["type", "cls"]).agg(records=("cat", "size"), with_category=("cat", lambda x: x.notna().sum()), with_reported_rate=("has_reported", "sum")).reset_index().sort_values("records", ascending=False); tm.to_csv(ROOT / "outputs/immune_prs/42a_type_map.csv", index=False)
L("\n-- extracted type -> proposed class (records; with a frequency category 1-5; with a reported count/interval)"); [L(f"   {r.type:18s} -> {r.cls:32s} {mk(r.records):>5s}  {mk(r.with_category):>5s}  {mk(r.with_reported_rate):>5s}") for r in tm.itertuples()]
Ep = R[R.epileptic]; L(f"\n-- epileptic records {len(Ep)}: frequency field: " + ", ".join(f"{k}: {v}" for k, v in Ep.freq_raw.value_counts().items()))
L(f"   usable category (1-5): {int(Ep.cat.notna().sum())} ({100 * Ep.cat.notna().mean():.0f}%); 'not sure' but with a reported count/interval: {int((Ep.cat.isna() & Ep.has_reported).sum())}; 'not sure' with seizures since last visit = no: {int((Ep.cat.isna() & (Ep.since == 'no')).sum())}, = yes: {int((Ep.cat.isna() & (Ep.since == 'yes')).sum())}, unsure: {int((Ep.cat.isna() & (Ep.since == 'unsure')).sum())}")
L("\n-- frequency category by proposed class (epileptic records with a category)"); ct = pd.crosstab(Ep[Ep.cat.notna()].cls, Ep[Ep.cat.notna()].cat.astype(int)); ct.columns = ["<1/y", "1/y-<1/mo", "1/mo-<1/wk", "1/wk-<1/d", ">=1/d"]; [L("   " + l) for l in ct.map(mk).to_string().split("\n")]
# visit-level read-out
V = Ep.groupby(["record_id", "note_date"]).agg(maxcat=("cat", "max"), n_types=("cat", "size"), any_yes=("since", lambda x: (x == "yes").any())).reset_index(); V = pan[["record_id", "note_date", "t_years", "state", "lsd_date"]].merge(V, on=["record_id", "note_date"], how="left")
V["f"] = np.where(V.maxcat.notna(), V.maxcat, np.where((V.state == "S"), 0, np.nan)); V["t"] = V.t_years.astype(float); V = V.merge(pat[["record_id", "dr"]], on="record_id", how="left"); V["geno"] = V.record_id.isin(geno)
L(f"\n-- visit-level read-out (panel visits {len(V)} in {V.record_id.nunique()} patients): frequency category 1-5 at {int(V.maxcat.notna().sum())} visits; seizure-free (panel state) without a category at {int(((V.f == 0)).sum())}; not usable {int(V.f.isna().sum())} ({100 * V.f.isna().mean():.0f}%)")
L("   among visits with panel state 'ongoing' (" + str(int((V.state == 'O').sum())) + f"): frequency category present at {100 * V[V.state == 'O'].maxcat.notna().mean():.0f}%; among 'seizure-free' visits ({int((V.state == 'S').sum())}): a category 1-5 is recorded at {100 * V[V.state == 'S'].maxcat.notna().mean():.0f}% (categories there: " + ", ".join(f"{int(k)}: {mk(v)}" for k, v in V[(V.state == 'S') & V.maxcat.notna()].maxcat.value_counts().sort_index().items()) + ")")
L("   read-out distribution (0 = seizure-free ... 5 = daily): " + ", ".join(f"{int(k)}: {v}" for k, v in V.f.value_counts().sort_index().items()))
out = []
for lab, d in [("all patients with extracted notes", V), ("genotyped analysis set", V[V.geno]), ("genotyped, drug-resistant", V[V.geno & (V.dr == 1)]), ("genotyped, not drug-resistant", V[V.geno & (V.dr == 0)])]:
    u = d[d.f.notna()]; g = u.groupby("record_id"); n_u = g.size(); span = g.t.max() - g.t.min(); n_cat = d[d.maxcat.notna()].groupby("record_id").size(); n_distinct = g.f.nunique()
    rec = dict(cohort=lab, patients=d.record_id.nunique(), visits=len(d), usable_visits=len(u), pts_ge2=int((n_u >= 2).sum()), pts_ge3=int((n_u >= 3).sum()), pts_ge5=int((n_u >= 5).sum()), pts_ge2_with_category=int((n_cat >= 2).sum()), pts_ge3_with_category=int((n_cat >= 3).sum()), pts_changing_category=int((n_distinct >= 2).sum()), median_usable_visits=float(n_u.median()) if len(n_u) else np.nan, median_span_years_ge2=float(span[n_u >= 2].median()) if (n_u >= 2).any() else np.nan); out.append(rec)
    L(f"\n-- {lab}: {rec['patients']} patients, {rec['visits']} visits, usable read-out at {rec['usable_visits']} ({100 * rec['usable_visits'] / max(rec['visits'], 1):.0f}%)")
    L(f"   patients with >= 2 usable visits {rec['pts_ge2']}; >= 3: {rec['pts_ge3']}; >= 5: {rec['pts_ge5']}; median usable visits {rec['median_usable_visits']:.0f}; median span among those with >= 2: {rec['median_span_years_ge2']:.1f} y")
    L(f"   patients with >= 2 visits carrying a frequency category (1-5): {rec['pts_ge2_with_category']}; >= 3: {rec['pts_ge3_with_category']}; patients whose read-out changes category at least once: {rec['pts_changing_category']}")
pd.DataFrame(out).to_csv(ROOT / "outputs/immune_prs/42a_feasibility.csv", index=False)
u = V[V.geno & V.f.notna()].sort_values(["record_id", "t"]); u["nxt"] = u.groupby("record_id").f.shift(-1); u["gap"] = u.groupby("record_id").t.shift(-1) - u.t; tr = u[u.nxt.notna()]
L(f"\n-- consecutive usable visits (genotyped): {len(tr)} pairs; median gap {tr.gap.median():.2f} y. From (rows) to (columns), 0 = seizure-free ... 5 = daily:"); [L("   " + l) for l in pd.crosstab(tr.f.astype(int), tr.nxt.astype(int)).map(mk).to_string().split("\n")]
L(f"   same category {100 * (tr.f == tr.nxt).mean():.0f}%; moved by one {100 * ((tr.f - tr.nxt).abs() == 1).mean():.0f}%; by two or more {100 * ((tr.f - tr.nxt).abs() >= 2).mean():.0f}%; improved {100 * (tr.nxt < tr.f).mean():.0f}%, worsened {100 * (tr.nxt > tr.f).mean():.0f}%")
# is a missing category related to how recent the last seizure was? (ongoing visits only)
o = V[(V.state == "O") & V.lsd_date.notna()].copy(); o["days"] = (pd.to_datetime(o.note_date) - pd.to_datetime(o.lsd_date, errors="coerce")).dt.days; o = o[o.days.between(0, 3650)]; o["bin"] = pd.cut(o.days, [-1, 30, 90, 365, 3650], labels=["<= 30 d", "31-90 d", "91-365 d", "> 1 y"])
L("\n-- 'ongoing' visits: share with a frequency category, by time since the last seizure: " + "; ".join(f"{k}: {100 * g.maxcat.notna().mean():.0f}% of {len(g)}" for k, g in o.groupby("bin", observed=True)))
log.close()
