"""Episodes of a newly started antiseizure medication (ASM) and time to 12-month seizure freedom."""
import json, pathlib, re, collections, datetime as dt, numpy as np, pandas as pd
ROOT = pathlib.Path("/path/to/project"); G = ROOT / "genetic_data/derived"; TR = G / "prs_corrected/trajectory"; SRC = pathlib.Path("/path/to/notes_extraction/runs/full/patients")
log = open(ROOT / "outputs/immune_prs/41a_log.txt", "w")
def L(*a): s = " ".join(str(x) for x in a); print(s); log.write(s + "\n")
src = (ROOT / "analyses/corrected_prs/320_asm_per_visit.py").read_text().split("\n"); i0 = next(i for i, l in enumerate(src) if l.startswith("STRICT")); i1 = next(i for i, l in enumerate(src) if l.startswith("rows = []")); ns = {"re": re}; exec("\n".join(src[i0:i1]), ns); classify = ns["classify"]
S = pd.read_csv(G / "immune_prs/scores_matrix.csv", dtype={"record_id": str}, usecols=["record_id"]); pan = pd.read_csv(TR / "panel_long_lsd_v2.csv", dtype=str); pan = pan[pan.record_id.isin(S.record_id)]
D = lambda s: dt.date.fromisoformat(str(s)[:10]) if isinstance(s, str) and re.match(r"\d{4}-\d{2}-\d{2}", str(s)) else None
rows = []; counts = collections.Counter()
for rid, pp in pan.groupby("record_id"):
    f = SRC / rid / "extraction.json"
    if not f.exists(): continue
    j = json.load(open(f)); enc = {}
    for e in (j.get("encounters") or {}).values():
        if isinstance(e, dict) and D(e.get("note_dt")): enc[D(e.get("note_dt"))] = e
    hist_raw = [it.get("drug") for it in (((j.get("call1") or {}).get("asm_history_prior") or {}).get("entries") or []) if isinstance(it, dict)]
    st = {D(r.note_date): (r.state, D(r.lsd_date)) for r in pp.itertuples() if D(r.note_date)}; dates = sorted(set(enc) | set(st)); dated = [d for d in dates if st.get(d, ("U", None))[0] in ("S", "O")]
    if not dated: continue
    first_note = dates[0]; last_dated = dated[-1]
    for variant, ok in [("strict", {"strict"}), ("strict+gabapentinoid", {"strict", "gabapentinoid"})]:
        def cl(x):
            c, k = classify(x); return k if c in ok else None
        hist = {cl(x) for x in hist_raw} - {None}; V = []
        for d in dates:
            e = enc.get(d, {}); meds = e.get("current_meds_at_visit") or []; lst = {cl(m.get("drug") if isinstance(m, dict) else m) for m in meds} - {None}
            plan = [(str(it.get("action")).lower(), cl(it.get("drug"))) for it in (e.get("medication_plan") or []) if isinstance(it, dict)]
            V.append(dict(d=d, has=bool(meds), lst=lst, starts={g for a, g in plan if a == "start" and g}, stops={g for a, g in plan if a == "stop" and g}, state=st.get(d, ("U", None))[0], lsd=st.get(d, ("U", None))[1]))
        seen = set(); pending = {}; eps = []; first_listed = None; prev_listed_date = None
        for i, v in enumerate(V):
            if v["has"]:
                if first_listed is None: first_listed = i; seen |= v["lst"]
                else:
                    for g in sorted(v["lst"] - seen):
                        if g in hist: counts[(variant, "excluded: in prior-ASM history")] += 1; pending.pop(g, None); continue
                        pd_ = pending.pop(g, None); fresh = pd_ is not None and prev_listed_date is not None and pd_ >= prev_listed_date
                        eps.append(dict(drug=g, start=pd_ if fresh else v["d"], anchor=i, source="plan+list" if fresh else "list"))
                    seen |= v["lst"]
                prev_listed_date = v["d"]
            for g in sorted(v["starts"]):
                if g not in seen and g not in hist and g not in pending: pending[g] = v["d"]
        for g, d0 in pending.items(): eps.append(dict(drug=g, start=d0, anchor=next(i for i, v in enumerate(V) if v["d"] == d0), source="plan only"))
        eps.sort(key=lambda e: e["start"]); known_sz = sorted({v["lsd"] for v in V if v["lsd"]} | {v["d"] for v in V if v["state"] == "O" and not v["lsd"]})
        for k, ep in enumerate(eps):
            s = ep["start"]; g = ep["drug"]; a = V[ep["anchor"]]; other = [e2["start"] for e2 in eps if e2["start"] > s and e2["drug"] != g]; nxt = min(other) if other else None
            st_start = st.get(s, ("U", None))[0]; elig = (st_start == "O") or any(s - dt.timedelta(days=365) <= x < s for x in known_sz)
            rec = dict(record_id=rid, variant=variant, drug=g, start_date=s.isoformat(), source=ep["source"], episode_no=k + 1, n_concomitant=len(a["lst"] - {g}), years_since_first_note=(s - first_note).days / 365.25, state_at_start=st_start, eligible=int(elig))
            for mode in ("visit", "mid"):
                Lz = s; t_first = np.nan; out = None; prev_d = s; end730 = s + dt.timedelta(days=730)
                for v in V:
                    d = v["d"]
                    if d <= s: continue
                    if v["state"] in ("S", "O"):
                        new = None
                        if v["lsd"] and Lz < v["lsd"] <= d: new = v["lsd"]
                        elif v["state"] == "O" and not v["lsd"]: new = d if mode == "visit" else prev_d + (d - prev_d) / 2
                        if new and new > Lz:
                            Lz = new
                            if np.isnan(t_first): t_first = (new - s).days
                        T = Lz + dt.timedelta(days=365)
                        if d >= T and T <= end730: out = ((T - s).days, 1, "event"); break
                        prev_d = d
                    if d > end730: break
                    if (v["has"] and d > a["d"] and g not in v["lst"]) or g in v["stops"]: out = ((d - s).days, 0, "discontinued"); break
                    if nxt and d >= nxt: out = ((nxt - s).days, 0, "different new ASM"); break
                if out is None: out = ((min(last_dated, end730) - s).days, 0, "administrative end (24 months)" if last_dated >= end730 else "lost to follow-up")
                sfx = "" if mode == "visit" else "_mid"; rec.update({"time_days" + sfx: max(out[0], 0), "event" + sfx: out[1], "reason" + sfx: out[2], "t_first_sz_days" + sfx: t_first})
            rows.append(rec)
E = pd.DataFrame(rows); (G / "immune_prs").mkdir(exist_ok=True); E.to_csv(G / "immune_prs/new_asm_episodes.csv", index=False)
L(f"=== 41a: patients in the genotyped analysis set with extracted notes and a dated visit: {E.record_id.nunique() if len(E) else 0} with at least one episode (of {pan.record_id.nunique()} with a panel)")
for variant, e in E.groupby("variant"):
    L(f"\n-- {variant}: episodes {len(e)} in {e.record_id.nunique()} patients; excluded as re-trials of a drug in the prior-ASM history: {counts[(variant, 'excluded: in prior-ASM history')]}")
    L("   by source:", e.source.value_counts().to_dict()); L("   state at the start visit:", e.state_at_start.value_counts().to_dict()); el = e[e.eligible == 1]
    L(f"   eligible (ongoing seizures at start): {len(el)} episodes in {el.record_id.nunique()} patients; episodes per patient: {el.groupby('record_id').size().value_counts().sort_index().to_dict()}")
    L("   concomitant ASMs at start (eligible):", el.n_concomitant.clip(upper=3).value_counts().sort_index().rename({3: '3+'}).to_dict()); L("   most frequent new drugs (eligible, count >= 5):", {k: int(v) for k, v in el.drug.value_counts().items() if v >= 5})
log.close()
