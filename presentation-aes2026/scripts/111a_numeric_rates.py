"""Numeric seizure rate per note-day (highest among epileptic records with a numeric reported frequency), seizures per 28 days, for the frequency-change analysis."""
import json, pathlib, pandas as pd
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients"); TR = G/"derived/prs_corrected/trajectory"
U = {"days": 1, "weeks": 7, "months": 30.4375, "years": 365.25}; best = {}
for pdir in sorted(SRC.glob("*/")):
    f = pdir/"extraction.json"
    if not f.exists(): continue
    for e in (json.load(open(f)).get("encounters") or {}).values():
        if not isinstance(e, dict): continue
        key = (pdir.name, str(e.get("note_dt"))[:10])
        for t in (e.get("seizure_types_documented") or []):
            if not (isinstance(t, dict) and t.get("is_epileptic") is True): continue
            rf = t.get("reported_frequency")
            if not isinstance(rf, dict): continue
            try: c = float(rf.get("seizure_count")); iv = float(rf.get("interval_value")); u = U[str(rf.get("interval_unit"))]
            except Exception: continue
            if c < 0 or iv <= 0: continue
            best[key] = max(best.get(key, 0.0), c / (iv * u) * 28)
d = pd.DataFrame([(k[0], k[1], v) for k, v in best.items()], columns=["record_id", "note_date", "rate28"]); d.to_csv(TR/"noteday_numeric_rate_111.csv", index=False)
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id); a = d[d.record_id.isin(ids)]
print(f"analysis-set note-days with a numeric rate: {len(a)} in {a.record_id.nunique()} patients; rate > 0: {(a.rate28 > 0).sum()}; median rate per 28 days where > 0: {a.rate28[a.rate28 > 0].median():.2f}; quartiles {a.rate28[a.rate28 > 0].quantile(.25):.2f}-{a.rate28[a.rate28 > 0].quantile(.75):.2f}")
