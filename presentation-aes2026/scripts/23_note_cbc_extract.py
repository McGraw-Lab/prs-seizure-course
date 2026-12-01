"""Extract blood-count values written into the EP343 ambulatory notes for the instrument check of the neutrophil-count PRS."""
import re, numpy as np, pandas as pd, polars as pl
ROOT = "/path/to/project"; G = f"{ROOT}/genetic_data"; DEM = f"{ROOT}/prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt"
ANC = re.compile(r"(?i)\b(?:ANC|abs(?:olute)?\.?\s*neut(?:rophil)?s?(?:\s*count)?|neutrophils?,?\s*abs(?:olute)?)\b\W{0,12}(\d+(?:\.\d+)?)")
ALC = re.compile(r"(?i)\b(?:ALC|abs(?:olute)?\.?\s*lymph(?:ocyte)?s?(?:\s*count)?|lymphocytes?,?\s*abs(?:olute)?)\b\W{0,12}(\d+(?:\.\d+)?)")
def val(rx, txt, hi):
    m = rx.search(txt or "")
    if not m: return np.nan
    v = float(m.group(1)); v = v / 1000 if 100 <= v <= 30000 else v
    return v if 0.05 <= v <= hi else np.nan
link = pd.read_csv(f"{ROOT}/outputs/rpdr_linkage/cohort_to_rpdr.csv", dtype=str)[["record_id", "EMPI"]].dropna().drop_duplicates("EMPI")
S = pd.read_csv(f"{G}/derived/immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id"]]; link = link[link.record_id.isin(S.record_id)]
dem = pd.read_csv(DEM, sep="|", dtype=str, usecols=["EMPI", "Sex_At_Birth", "Gender_Legal_Sex", "Date_of_Birth"]); dem["dob"] = pd.to_datetime(dem.Date_of_Birth, errors="coerce"); dem["sex"] = np.where(dem.Sex_At_Birth.fillna(dem.Gender_Legal_Sex).str.upper().str.startswith("F"), "F", "M")
notes = pl.scan_parquet(f"{ROOT}/outputs/rpdr_linkage/notes.parquet").filter(pl.col("EMPI").is_in(link.EMPI.tolist())).select(["EMPI", "Report_Date_Time", "Report_Type", "Report_Description", "Report_Text"]).collect().to_pandas()
notes = notes[notes.Report_Text.str.contains(r"(?i)\b(?:ANC|neut|lymph|ALC)", na=False)].copy()
notes["anc"] = [val(ANC, t, 50) for t in notes.Report_Text]; notes["alc"] = [val(ALC, t, 20) for t in notes.Report_Text]; notes = notes[notes.anc.notna() | notes.alc.notna()].copy()
notes["date"] = pd.to_datetime(notes.Report_Date_Time, errors="coerce"); notes["ed"] = (notes.Report_Type.str.contains("ED", na=False) | notes.Report_Description.str.contains(r"\bED\b|Emergency", na=False)).astype(int)
notes = notes.merge(link, on="EMPI").merge(dem[["EMPI", "sex", "dob"]], on="EMPI", how="left"); notes["age"] = (notes.date - notes.dob).dt.days / 365.25; notes["nlr"] = notes.anc / notes.alc
out = notes[["record_id", "date", "ed", "anc", "alc", "nlr", "sex", "age"]].copy(); out["note_year"] = out.date.dt.year; out = out.drop(columns="date")
out.to_csv(f"{G}/derived/immune_prs/note_cbc_values.csv", index=False)
L = [f"23 note-recorded blood counts, EUR scored patients linked to RPDR: {link.record_id.nunique()}",
     f"reports with a usable value: {len(out)} (ED {int(out.ed.sum())}, outpatient {int((out.ed == 0).sum())}); patients with >= 1 ANC {out[out.anc.notna()].record_id.nunique()}, >= 1 ALC {out[out.alc.notna()].record_id.nunique()}, >= 1 NLR {out[out.nlr.notna()].record_id.nunique()}",
     f"patients with >= 1 outpatient ANC {out[(out.ed == 0) & out.anc.notna()].record_id.nunique()}; values per patient (ANC) median {out[out.anc.notna()].groupby('record_id').size().median():.0f}, max {out[out.anc.notna()].groupby('record_id').size().max()}",
     f"ANC x10^3/uL median {out.anc.median():.2f} (IQR {out.anc.quantile(.25):.2f}-{out.anc.quantile(.75):.2f}); ED median {out[out.ed == 1].anc.median():.2f}, outpatient {out[out.ed == 0].anc.median():.2f}; ALC median {out.alc.median():.2f}; NLR median {out.nlr.median():.2f}",
     f"note years {int(out.note_year.min())}-{int(out.note_year.max())}; sex F share {np.mean(out.drop_duplicates('record_id').sex == 'F'):.2f}"]
open(f"{ROOT}/outputs/immune_prs/23_extract_log.txt", "w").write("\n".join(L) + "\n"); print("\n".join(L))
