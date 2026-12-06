"""Frequency category per note-day (highest among epileptic records) for the trial emulation."""
import json, pathlib, pandas as pd
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients"); TR = G/"derived/prs_corrected/trajectory"
best = {}
for pdir in sorted(SRC.glob("*/")):
    f = pdir/"extraction.json"
    if not f.exists(): continue
    for e in (json.load(open(f)).get("encounters") or {}).values():
        if not isinstance(e, dict): continue
        key = (pdir.name, str(e.get("note_dt"))[:10])
        for t in (e.get("seizure_types_documented") or []):
            if not (isinstance(t, dict) and t.get("is_epileptic") is True): continue
            c = str(t.get("frequency") or "")[:1]
            if c in list("012345"): best[key] = max(best.get(key, -1), int(c))
d = pd.DataFrame([(k[0], k[1], v) for k, v in best.items()], columns=["record_id", "note_date", "freq_code"])
d["freq_cat"] = ["monthly_plus" if v >= 3 else "lt_monthly" for v in d.freq_code]; d.to_csv(TR/"noteday_frequency_107.csv", index=False)
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id); a = d[d.record_id.isin(ids)]
print(f"analysis-set note-days with a stated frequency category: {len(a)} (monthly or more {(a.freq_cat == 'monthly_plus').sum()}, less than monthly {(a.freq_cat == 'lt_monthly').sum()}) in {a.record_id.nunique()} patients")
