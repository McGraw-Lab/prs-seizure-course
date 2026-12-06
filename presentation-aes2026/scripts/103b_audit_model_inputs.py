"""Audit of how panel rows become model inputs."""
import pandas as pd, numpy as np, pathlib, warnings; warnings.filterwarnings("ignore")
G = pathlib.Path("/path/to/project/genetic_data"); TR = G/"derived/prs_corrected/trajectory"
ids = set(pd.read_csv(G/"derived/immune_prs/scores_matrix.csv", dtype=str, usecols=["record_id"]).record_id)
p = pd.read_csv(TR/"panel_long_lsd_v2.csv", dtype={"record_id": str}); print("columns:", list(p.columns))
p = p[p.record_id.isin(ids)].copy(); p["nd"] = pd.to_datetime(p.note_date); p["lsd"] = pd.to_datetime(p.lsd_date, errors="coerce")
print(f"note-days {len(p)} in {p.record_id.nunique()} patients; state S {sum(p.state=='S')}, O {sum(p.state=='O')}, U {sum(p.state=='U')}")
print("note-days with a last-seizure date by state:", p.groupby("state").lsd.apply(lambda s: f"{s.notna().sum()}/{len(s)}").to_dict())
pc = [c for c in p.columns if "prec" in c]; print("precision cols:", pc)
us = p[p.state != "U"].sort_values(["record_id", "nd"])
g = us.groupby("record_id"); n_us = g.size(); print(f"patients with >=1 usable {len(n_us)}; >=2 usable {(n_us>=2).sum()}")
# Model A intervals
us["prev_state"] = g.state.shift(); us["prev_nd"] = g.nd.shift(); iv = us.dropna(subset=["prev_state"]); iv = iv[iv.nd > iv.prev_nd]; gap = (iv.nd - iv.prev_nd).dt.days / 365.25
print(f"\nVISIT-STATE MODEL: intervals {len(iv)}; " + ", ".join(f"{a}->{b} {((iv.prev_state==a)&(iv.state==b)).sum()}" for a in "SO" for b in "SO") + f"; gap years median {gap.median():.2f} IQR {gap.quantile(.25):.2f}-{gap.quantile(.75):.2f} p90 {gap.quantile(.9):.2f}; gaps > 2 y {(gap>2).sum()}")
# does the since-last-visit window match the gap? notes skipped between usable notes (U notes in between)
allp = p.sort_values(["record_id","nd"]); allp["prev_any"] = allp.groupby("record_id").nd.shift(); x = us.merge(allp[["record_id","nd","prev_any"]], on=["record_id","nd"])
x = x.dropna(subset=["prev_nd"]); print(f"usable-note intervals where an undetermined note-day lies in between (the note's 'since last visit' refers to a shorter window than the model interval): {(x.prev_any > x.prev_nd).sum()} of {len(x)}")
# Model B events, replicating 331
ev = []; first_dated = 0; imputed = 0
for rid, d in us.groupby("record_id"):
    last = pd.NaT; prev_nd = pd.NaT; prev_state = None
    for _, r in d.iterrows():
        if pd.notna(r.lsd):
            if pd.isna(last): last = r.lsd; first_dated += 1
            elif r.lsd > last:
                ev.append(dict(inc=(r.lsd - last).days, state=r.state, retro=(pd.notna(prev_nd) and r.lsd <= prev_nd), lag=(r.nd - r.lsd).days, prec=r.get("lsd_precision", "")) ); last = r.lsd
        elif r.state == "O" and prev_state == "S": imputed += 1; last = prev_nd + (r.nd - prev_nd) / 2
        prev_nd = r.nd; prev_state = r.state
E = pd.DataFrame(ev); print(f"\nRELAPSE MODEL: patients with a first dated seizure {first_dated}; subsequent dated seizures (events before window trimming) {len(E)}; undated S->O relapses placed at gap midpoint {imputed}")
print("events by the state of the note that reported them:", E.state.value_counts().to_dict()); print("events by date precision:", E.prec.value_counts().to_dict())
print(f"events whose date is ON OR BEFORE the previous usable note (seizure learned about retrospectively): {E.retro.sum()} ({E.retro.mean():.1%})")
for lab, sub in [("all events", E), ("retrospective events", E[E.retro]), ("events reported by a seizure-free note", E[E.state=='S'])]:
    q = sub.inc; print(f"  {lab}: n {len(sub)}; advance of the date over the previous latest date: <=7 d {(q<=7).sum()}, 8-31 d {((q>7)&(q<=31)).sum()}, 32-183 d {((q>31)&(q<=183)).sum()}, >183 d {(q>183).sum()}")
print(f"days from reported seizure to the note that reported it: median {E.lag.median():.0f} (IQR {E.lag.quantile(.25):.0f}-{E.lag.quantile(.75):.0f})")
# ongoing notes that produce no event
us["lsd_prev_max"] = us.groupby("record_id").lsd.transform(lambda s: s.cummax().shift())
o = us[(us.state=="O") & us.prev_state.notna()]; print(f"\nongoing note-days after the first usable note: {len(o)}; with no date {o.lsd.isna().sum()}; with a date that does not advance the latest known date {((o.lsd.notna()) & (o.lsd <= o.lsd_prev_max)).sum()}; date advances {((o.lsd.notna()) & ((o.lsd > o.lsd_prev_max) | o.lsd_prev_max.isna())).sum()}")
s = us[(us.state=="S") & us.prev_state.notna()]; print(f"seizure-free note-days after the first: {len(s)}; with a date later than the previous usable note (state says no seizures, date says a seizure in the gap): {((s.lsd.notna()) & (s.lsd > s.prev_nd)).sum()}")
cp = pd.read_csv(TR/"modelB_counting_process_v2.csv", dtype={"record_id": str}); cp = cp[cp.record_id.isin(ids)]; print(f"\ncounting-process table (analysis set): patients {cp.record_id.nunique()}, events {cp.event.sum()}, person-years {(cp.stop-cp.start).sum():.0f}; DR patients {cp[cp.dr==1].record_id.nunique()}, events {cp[cp.dr==1].event.sum()}")
evp = cp.groupby("record_id").event.sum(); print("events per patient: 0:", (evp==0).sum(), " 1:", (evp==1).sum(), " 2-4:", ((evp>=2)&(evp<=4)).sum(), " 5-9:", ((evp>=5)&(evp<=9)).sum(), " >=10:", (evp>=10).sum(), f"; top 10% of patients carry {evp.sort_values(ascending=False).head(int(len(evp)*.1)).sum()/evp.sum():.0%} of events")
