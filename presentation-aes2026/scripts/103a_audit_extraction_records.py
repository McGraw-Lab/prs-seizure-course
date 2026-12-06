"""Audit of the per-note extraction as it feeds the models."""
import json, pathlib, re, datetime as dt, collections as C, pandas as pd, numpy as np
G = pathlib.Path("/path/to/project/genetic_data"); SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients")
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id)
m = lambda n: "<5" if 0 < n < 5 else str(n)
def show(title, cnt, top=30):
    print(f"\n## {title}");
    for k, v in sorted(cnt.items(), key=lambda x: -x[1])[:top]: print(f"   {str(k):60s} {m(v)}")
EPI = {"epileptic","focal","FOPA","FOIA","FBTC","generalized","GTC","absence","myoclonic","atonic","tonic","other_epileptic"}
NON = {"non_epileptic","psychogenic","syncope","migraine","other_non_epileptic","spells","insufficient_information"}
ty=C.Counter(); tyepi=C.Counter(); viol=C.Counter(); ssl=C.Counter(); fq=C.Counter(); sslfq=C.Counter(); dform=C.Counter(); rf=C.Counter(); rfcons=C.Counter()
enc_n=0; enc_empty=0; notes_n=0; notes_noenc=0; pts=0; why_O=C.Counter(); why_U=C.Counter(); quote=C.Counter(); nonepi_only=0; mixed=0; ntypes=C.Counter()
s_with_date_in_gap=C.Counter()
def pdate(s):
    s=str(s or "").strip()
    if re.fullmatch(r"\d{4}-\d{2}-\d{2}",s): return "day"
    if re.fullmatch(r"\d{4}-\d{2}",s): return "month"
    if re.fullmatch(r"\d{4}",s): return "year"
    if s in ("insufficient_information","insufficient information"): return "insufficient_information"
    if s in ("","None"): return "empty/null"
    return "other string"
def rate(r):
    try:
        c=float(r["seizure_count"]); v=float(r["interval_value"]); u=r["interval_unit"]
        mo=v*{"days":1/30.4375,"weeks":7/30.4375,"months":1.0,"years":12.0}[u]; return c/mo
    except Exception: return None
def cat(r):  # per month -> code
    if r>=30.4375: return "5"
    if r>=30.4375/7: return "4"
    if r>=1: return "3"
    if r>=1/12: return "2"
    return "1"
for pdir in sorted(SRC.glob("*/")):
    if pdir.name not in ids: continue
    f=pdir/"extraction.json"
    if not f.exists(): continue
    d=json.load(open(f)); pts+=1; enc=d.get("encounters") or {}; vis=d.get("visits") or []
    notes_n+=len(vis); notes_noenc+=sum(1 for v in vis if str(v["note_idx"]) not in {str(k) for k in enc})
    for e in enc.values():
        if not isinstance(e,dict): continue
        enc_n+=1; T=[t for t in (e.get("seizure_types_documented") or []) if isinstance(t,dict)]
        if not T: enc_empty+=1; why_U["no seizure type documented at all"]+=1; continue
        ep=[t for t in T if t.get("is_epileptic") is True]; ntypes[min(len(ep),4)]+=1
        if not ep: nonepi_only+=1; why_U["only non-epileptic / unclassified events"]+=1
        elif len(ep)<len(T): mixed+=1
        for t in T:
            k=str(t.get("type")); ty[k]+=1; e_=t.get("is_epileptic")
            tyepi[(k, str(e_))]+=1
            if k in EPI and e_ is not True: viol["epileptic-branch type flagged not epileptic"]+=1
            if k in NON and e_ is True: viol["non-epileptic/spells/insufficient type flagged epileptic"]+=1
            if k not in EPI and k not in NON: viol["type outside the hierarchy"]+=1
        for t in ep:
            s=str(t.get("seizures_since_last_visit")); f_=str(t.get("frequency") or "")[:1] or "none"; ssl[s]+=1; fq[str(t.get("frequency"))]+=1; sslfq[(s,f_)]+=1
            dform[pdate(t.get("last_seizure_date"))]+=1; quote["quote present" if t.get("evidence_quote") else "no quote on type record"]+=1
            r=rate(t.get("reported_frequency")) if isinstance(t.get("reported_frequency"),dict) else None
            rf["reported_frequency object present" if r is not None else "absent"]+=1
            if r is not None and f_ in "12345": rfcons["numeric rate agrees with category" if cat(r)==f_ else ("numeric rate implies HIGHER category" if cat(r)>f_ else "numeric rate implies LOWER category")]+=1
            elif r is not None: rfcons["numeric rate present, category not 1-5 ("+f_+")"]+=1
        if ep:
            S=[t.get("seizures_since_last_visit") for t in ep]; F=[str(t.get("frequency") or "") for t in ep]; hi=any(x.startswith(("3 -","4 -","5 -")) for x in F)
            if "yes" in S: why_O["O: 'yes' since last visit" + (" (+ frequency >= monthly)" if hi else "")]+=1
            elif hi: why_O["O: frequency >= monthly only; since-last-visit = " + ("all no" if all(s=="no" for s in S) else "unsure/mixed")]+=1
            elif all(s=="no" for s in S): why_O["S: all epileptic types 'no'"]+=1
            else: why_U["epileptic type present, since-last-visit unsure (no >= monthly frequency)"]+=1
print(f"analysis-set patients with extraction: {pts}; notes submitted {notes_n}; notes with no encounter returned {m(notes_noenc)}; encounters {enc_n}; encounters with empty seizure list {enc_empty}; non-epileptic-only {nonepi_only}; mixed epileptic + non-epileptic {mixed}")
show("seizure type label (all records)", ty); show("type x is_epileptic", tyepi, 40); show("hierarchy rule violations", viol)
show("number of epileptic types per encounter (4 = 4+)", ntypes); show("seizures_since_last_visit (epileptic records)", ssl); show("frequency category (epileptic records)", fq)
show("since-last-visit x frequency code (epileptic records)", sslfq, 40); show("reported_frequency numeric object", rf); show("numeric rate vs category", rfcons)
show("last_seizure_date format (epileptic records)", dform); show("evidence quote on type record", quote)
show("how each encounter got its state (per note, before same-day merge)", why_O); show("why undetermined", why_U)
