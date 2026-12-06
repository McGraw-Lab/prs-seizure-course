"""Is the last-seizure date stated in the note or inferred by the model (for example from a frequency)? Proxy."""
import json, pathlib, re, collections as C, pandas as pd, datetime as dt
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients")
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id); m = lambda n: "<5" if 0 < n < 5 else str(n)
MON = r"jan(uary)?|feb(ruary)?|mar(ch)?|apr(il)?|may|june?|july?|aug(ust)?|sep(t(ember)?)?|oct(ober)?|nov(ember)?|dec(ember)?"
TIMING = re.compile(r"\b(" + MON + r")\b|\b\d{1,2}/\d{1,2}(/\d{2,4})?\b|\b\d{1,2}/\d{4}\b|\b(19|20)\d{2}\b|\b(ago|yesterday|today|this morning|last night|last (week|month|year|monday|tuesday|wednesday|thursday|friday|saturday|sunday)|"
                    r"(this|past) (week|month|weekend)|since (the )?last|most recent|last (seizure|event|episode|one|sz|gtc|aura)|earlier this|on (monday|tuesday|wednesday|thursday|friday|saturday|sunday)|"
                    r"(\d+|one|two|three|four|five|six|several|few|couple( of)?) (days?|weeks?|months?|years?) (ago|prior|before|free)|seizure[- ]free (since|for)|none since|no (seizures?|events?) (since|for|in))\b", re.I)
FQ = {"5": "daily", "4": "weekly", "3": "monthly", "2": "1/y to <1/mo", "1": "<1/y", "S": "single", "6": "not sure", "": "not sure"}
tab = C.Counter(); nd = {}
for pdir in sorted(SRC.glob("*/")):
    if pdir.name not in ids or not (pdir/"extraction.json").exists(): continue
    for e in (json.load(open(pdir/"extraction.json")).get("encounters") or {}).values():
        if not isinstance(e, dict): continue
        key = (pdir.name, str(e.get("note_dt"))); cur = nd.setdefault(key, dict(any_epi=False, best=None))
        for t in (e.get("seizure_types_documented") or []):
            if not (isinstance(t, dict) and t.get("is_epileptic") is True): continue
            cur["any_epi"] = True; f = FQ.get(str(t.get("frequency") or "")[:1], "not sure"); s = str(t.get("last_seizure_date") or "")
            has = bool(re.fullmatch(r"\d{4}(-\d{2}){0,2}", s)); q = str(t.get("evidence_quote") or "") + " " + str((t.get("reported_frequency") or {}).get("original_text") if isinstance(t.get("reported_frequency"), dict) else "")
            kind = "no date" if not has else ("date, timing wording in quotation" if TIMING.search(q) else "date, NO timing wording in quotation")
            same = has and len(s) == 10 and s == str(e.get("note_dt"))
            tab[(f, kind)] += 1; tab[(f, "  of which date = note date")] += int(same); tab[(f, "  of which date = note date and no timing wording")] += int(same and kind.endswith("NO timing wording in quotation"))
            if has and (cur["best"] is None or s > cur["best"][0]): cur["best"] = (s, kind, f)
rows = ["daily", "weekly", "monthly", "1/y to <1/mo", "<1/y", "single", "not sure"]; cols = ["no date", "date, timing wording in quotation", "date, NO timing wording in quotation", "  of which date = note date", "  of which date = note date and no timing wording"]
print("epileptic records by frequency category"); print(f"{'':14s}" + "".join(f"{c[:34]:>36s}" for c in cols))
for r in rows + ["ALL"]:
    v = [sum(tab[(x, c)] for x in rows) if r == "ALL" else tab[(r, c)] for c in cols]; print(f"{r:14s}" + "".join(f"{m(x):>36s}" for x in v))
n = len(nd); epi = sum(v["any_epi"] for v in nd.values()); k = C.Counter(v["best"][1] if v["best"] else ("no date, epileptic type documented" if v["any_epi"] else "no epileptic seizure type documented") for v in nd.values())
print(f"\nnote-days {n}; with an epileptic type {epi}"); [print(f"   {a:55s} {m(b)}  ({b/n:.1%} of note-days)") for a, b in k.most_common()]
