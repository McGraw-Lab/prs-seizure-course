"""Feasibility of a measured-blood-count test of the neutrophil-PRS lead."""
import re, polars as pl, pandas as pd
OUT = "/path/to/project/outputs/immune_prs/22_cbc_notes_feasibility.txt"; G = "/path/to/project/genetic_data"
link = pd.read_csv("/path/to/project/outputs/rpdr_linkage/cohort_to_rpdr.csv", dtype=str)[["record_id", "EMPI"]].dropna()
S = pd.read_csv(f"{G}/derived/immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id"]]; eur = set(S.record_id)
cp = pd.read_csv(f"{G}/derived/prs_corrected/trajectory/modelB_counting_process_v2.csv", dtype={"record_id": str}); dr_modelB = set(cp[cp.dr == 1].record_id) & eur
link["eur"] = link.record_id.isin(eur); link["drB"] = link.record_id.isin(dr_modelB); e2 = link.set_index("EMPI")
P = {"ANC (absolute neutrophil count)": r"(?i)\b(?:ANC|abs(?:olute)?\.?\s*neut(?:rophil)?s?(?:\s*count)?|neutrophils?,?\s*abs(?:olute)?)\b\W{0,12}\d+(?:\.\d+)?",
     "neutrophil %": r"(?i)\b(?:neutrophils?|neuts?|segs?|polys)\b\s*(?:%|percent)?\W{0,10}\d{1,2}(?:\.\d+)?\s*%?",
     "WBC": r"(?i)\b(?:WBC|white\s+blood\s+cell(?:s|\s+count)?|leukocytes?)\b\W{0,12}\d{1,3}(?:\.\d+)?",
     "ALC / lymphocyte %": r"(?i)\b(?:ALC|abs(?:olute)?\.?\s*lymph(?:ocyte)?s?(?:\s*count)?|lymphocytes?|lymphs?)\b\W{0,12}\d+(?:\.\d+)?",
     "CBC mentioned at all": r"(?i)\b(?:CBC|complete\s+blood\s+count)\b"}
notes = pl.scan_parquet("/path/to/project/outputs/rpdr_linkage/notes.parquet").select(["EMPI", "Report_Date_Time", "Report_Description", "Report_Text"]).collect()
lines = [f"22 CBC-in-notes feasibility: reports {notes.height}, patients {notes['EMPI'].n_unique()}; analysis sets: EUR with immune scores {len(eur)}, DR Model B v2 {len(dr_modelB)}"]
for lab, pat in P.items():
    hit = notes.filter(pl.col("Report_Text").str.contains(pat)); em = set(hit["EMPI"].to_list())
    in_eur = sum(1 for x in em if x in e2.index and bool(e2.loc[x, "eur"] if not isinstance(e2.loc[x, "eur"], pd.Series) else e2.loc[x, "eur"].any()))
    in_dr = sum(1 for x in em if x in e2.index and bool(e2.loc[x, "drB"] if not isinstance(e2.loc[x, "drB"], pd.Series) else e2.loc[x, "drB"].any()))
    per = hit.group_by("EMPI").len()["len"]; lines.append(f"  {lab:32s} reports {hit.height:6d} | patients {len(em):4d} (EUR scored {in_eur:3d}, DR Model B {in_dr:3d}) | reports per patient median {per.median() if len(per) else 0:.0f}")
# the note types that carry ANC values (descriptions only, counts)
anc = notes.filter(pl.col("Report_Text").str.contains(P["ANC (absolute neutrophil count)"])); lines.append("  report descriptions carrying an ANC value (top 8): " + "; ".join(f"{d} {n}" for d, n in anc.group_by("Report_Description").len().sort("len", descending=True).head(8).iter_rows()))
open(OUT, "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
