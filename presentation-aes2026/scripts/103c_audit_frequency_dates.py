"""Audit of frequency categories and last-seizure dates in the extracted records."""
import json, pathlib, re, collections as C, pandas as pd, datetime as dt
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients")
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id); m = lambda n: "<5" if 0 < n < 5 else str(n)
def rate(r):
    try: return float(r["seizure_count"]) / (float(r["interval_value"]) * {"days":1/30.4375,"weeks":7/30.4375,"months":1.0,"years":12.0}[r["interval_unit"]])
    except Exception: return None
cross=C.Counter(); lag=C.Counter(); flip=C.Counter(); filt=C.Counter()
for pdir in sorted(SRC.glob("*/")):
    if pdir.name not in ids or not (pdir/"extraction.json").exists(): continue
    d=json.load(open(pdir/"extraction.json"))
    for e in (d.get("encounters") or {}).values():
        if not isinstance(e,dict): continue
        ep=[t for t in (e.get("seizure_types_documented") or []) if isinstance(t,dict) and t.get("is_epileptic") is True]
        hi_cat=any(str(t.get("frequency") or "")[:1] in "345" and str(t.get("frequency") or "")[:1]!="" for t in ep); yes=any(t.get("seizures_since_last_visit")=="yes" for t in ep)
        hi_num=False
        for t in ep:
            f=str(t.get("frequency") or "")[:1]; r=rate(t.get("reported_frequency")) if isinstance(t.get("reported_frequency"),dict) else None
            if r is not None and f in "12345" and f:
                cross[("category >= monthly" if f in "345" else "category < monthly", "numeric >= monthly" if r>=1 else "numeric < monthly")]+=1
            if r is not None and r>=1: hi_num=True
            s=str(t.get("last_seizure_date") or "")
            if re.fullmatch(r"\d{4}-\d{2}-\d{2}",s):
                try:
                    k=(dt.date.fromisoformat(str(e.get("note_dt")))-dt.date.fromisoformat(s)).days
                    lag["same day as note" if k==0 else "1-7 d before" if 0<k<=7 else "8-31 d" if 7<k<=31 else "32-365 d" if 31<k<=365 else "> 365 d" if k>365 else "after note"]+=1
                except Exception: pass
        if ep and not yes:
            allno = all(t.get("seizures_since_last_visit")=="no" for t in ep)
            if hi_num and not hi_cat: flip["would become ongoing if the numeric rate were used (now " + ("seizure-free" if allno else "undetermined") + ")"]+=1
print("category vs numeric rate across the monthly threshold:"); [print("  ",k,m(v)) for k,v in sorted(cross.items())]
print("day-precision last-seizure dates relative to the note:"); [print("  ",k,m(v)) for k,v in lag.most_common()]
print("state changes if numeric rate replaced the category:"); [print("  ",k,m(v)) for k,v in flip.items()] or print("   none")
