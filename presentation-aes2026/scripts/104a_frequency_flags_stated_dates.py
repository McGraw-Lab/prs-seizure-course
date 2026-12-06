"""Inputs for the sensitivity analyses of the relapse model: frequency flags per patient and stated-date flags per note-day."""
import json, pathlib, re, collections as C, pandas as pd
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients"); TR = G/"derived/prs_corrected/trajectory"
src = open("/path/to/project/analyses/immune_prs/103d_audit_date_stated_vs_inferred.py").read(); exec(src[src.index("MON = "):src.index("FQ = ")])   # the 103d timing-wording pattern, unchanged
m = lambda n: "<5" if 0 < n < 5 else str(n); top = {}; nd = {}
for pdir in sorted(SRC.glob("*/")):
    f = pdir/"extraction.json"
    if not f.exists(): continue
    for e in (json.load(open(f)).get("encounters") or {}).values():
        if not isinstance(e, dict): continue
        key = (pdir.name, str(e.get("note_dt")))
        for t in (e.get("seizure_types_documented") or []):
            if not (isinstance(t, dict) and t.get("is_epileptic") is True): continue
            c = str(t.get("frequency") or "")[:1]; top[pdir.name] = max(top.get(pdir.name, 0), int(c) if c in "345" and c else 0)
            s = str(t.get("last_seizure_date") or "")
            if re.fullmatch(r"\d{4}(-\d{2}){0,2}", s):
                q = str(t.get("evidence_quote") or "") + " " + str((t.get("reported_frequency") or {}).get("original_text") if isinstance(t.get("reported_frequency"), dict) else "")
                if key not in nd or s > nd[key][0]: nd[key] = (s, bool(TIMING.search(q)))
fl = pd.DataFrame({"record_id": list(top), "max_freq_code": list(top.values())}); fl["ever_daily"] = (fl.max_freq_code == 5).astype(int); fl["ever_weekly_plus"] = (fl.max_freq_code >= 4).astype(int); fl["ever_monthly_plus"] = (fl.max_freq_code >= 3).astype(int)
fl.to_csv(TR/"frequency_flags_104.csv", index=False)
p = pd.read_csv(TR/"panel_long_lsd_v2.csv", dtype=str, keep_default_na=False); st = [nd.get((r, d), ("", False))[1] for r, d in zip(p.record_id, p.note_date)]
p["lsd_date_stated"] = [l if s else "" for l, s in zip(p.lsd_date, st)]; p.to_csv(TR/"panel_long_lsd_v2_stated.csv", index=False)
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id); a = fl[fl.record_id.isin(ids)]; pa = p[p.record_id.isin(ids)]
print(f"analysis-set patients with an epileptic record: {len(a)}; ever daily {m(a.ever_daily.sum())}; ever weekly or daily {m(a.ever_weekly_plus.sum())}; ever monthly or more {m(a.ever_monthly_plus.sum())}")
print(f"analysis-set note-days {len(pa)}; with a date {(pa.lsd_date != '').sum()}; kept as stated {(pa.lsd_date_stated != '').sum()}; set to missing {((pa.lsd_date != '') & (pa.lsd_date_stated == '')).sum()}")
