"""Visit-level seizure-frequency read-out for the trajectory analysis."""
import json, glob, pathlib, re, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data/derived"; TR = G / "prs_corrected/trajectory"; log = open(ROOT / "outputs/immune_prs/42b_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
CLASS = {"FBTC": "FBTC", "GTC": "FBTC", "FOIA": "FIA", "FOPA": "FPA", "focal": "focal_unspecified", "epileptic": "unclear", "other_epileptic": "unclear"}; NONEP = {"non_epileptic", "psychogenic", "syncope", "spells", "migraine", "other_non_epileptic", "insufficient_information"}
rows = []; single = []
for f in sorted(glob.glob("/path/to/notes_extraction/runs/full/patients/*/extraction.json")):
    rid = pathlib.Path(f).parent.name; j = json.load(open(f))
    for e in (j.get("encounters") or {}).values():
        if not isinstance(e, dict) or not e.get("note_dt"): continue
        for it in (e.get("seizure_types_documented") or []):
            if not isinstance(it, dict): continue
            t = str(it.get("type")); m = re.match(r"([1-5]) - ", str(it.get("frequency")))
            if it.get("is_epileptic") and t not in NONEP: single.append(dict(record_id=rid, single=int(str(it.get("frequency")).startswith("Single event")), cat=int(m.group(1)) if m else 0))
            if not it.get("is_epileptic") or t in NONEP or t not in CLASS or not m: continue
            rows.append(dict(record_id=rid, note_date=str(e["note_dt"])[:10], cls=CLASS[t], lev=int(m.group(1)) - 1))
R = pd.DataFrame(rows); mx = lambda d: d.groupby(["record_id", "note_date"]).lev.max()
pan = pd.read_csv(TR / "panel_long_lsd_v2.csv", dtype=str)[["record_id", "note_date", "t_years", "state"]].set_index(["record_id", "note_date"])
pan["cat_main"] = mx(R); pan["cat_three"] = mx(R[R.cls.isin(["FBTC", "FIA", "FPA"])]); pan["cat_fbtc"] = mx(R[R.cls == "FBTC"]); pan["cat_disabling"] = mx(R[R.cls.isin(["FBTC", "FIA"])]); sf = pan.state == "S"
for k in ["main", "three", "fbtc", "disabling"]: pan["lev_" + k] = np.where(pan["cat_" + k].notna(), pan["cat_" + k], np.where(sf, 0, np.nan))
pan["lev_main_state_wins"] = np.where(sf, 0, pan.cat_main); pan["has_cat_main"] = pan.cat_main.notna().astype(int); pan = pan.reset_index().drop(columns=[c for c in pan.columns if c.startswith("cat_")])
S = pd.read_csv(G / "immune_prs/scores_matrix.csv", dtype={"record_id": str}, usecols=["record_id"]); pan["genotyped"] = pan.record_id.isin(S.record_id).astype(int); (G / "immune_prs").mkdir(exist_ok=True); pan.to_csv(G / "immune_prs/seizure_frequency_panel.csv", index=False)
SG = pd.DataFrame(single).groupby("record_id").agg(n_epileptic_records=("single", "size"), n_single_event=("single", "sum"), n_cat_ge2=("cat", lambda x: (x >= 2).sum()), n_cat_any=("cat", lambda x: (x >= 1).sum())).reset_index(); SG.to_csv(G / "immune_prs/seizure_frequency_single_event.csv", index=False)
g = pan[pan.genotyped == 1]; L(f"=== 42b: visit-level seizure-frequency read-out; genotyped analysis set {g.record_id.nunique()} patients, {len(g)} visits")
for k, lab in [("lev_main", "main"), ("lev_main_state_wins", "main, state wins"), ("lev_three", "FBTC / FIA / FPA only"), ("lev_disabling", "FBTC or FIA"), ("lev_fbtc", "FBTC only")]:
    u = g[g[k].notna()]; n = u.groupby("record_id").size(); L(f"   {lab:24s} usable visits {len(u):5d}; patients with >= 2: {int((n >= 2).sum())}, >= 3: {int((n >= 3).sum())}; levels 0-4: " + ", ".join(f"{int(a)}: {b}" for a, b in u[k].value_counts().sort_index().items()))
sg = SG[SG.record_id.isin(S.record_id)]; L(f"   single-event records: {int(sg.n_single_event.sum())} in {int((sg.n_single_event > 0).sum())} genotyped patients; of these, never a category of 1 per year or more: {int(((sg.n_single_event > 0) & (sg.n_cat_ge2 == 0)).sum())}")
log.close()
