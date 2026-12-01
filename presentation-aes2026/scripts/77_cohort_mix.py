"""Patient mix of the 307-patient analysis set for one talk slide."""
import numpy as np, pandas as pd, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt, shutil
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
ROOT = "/path/to/project"; G = f"{ROOT}/genetic_data"; TR = f"{G}/derived/prs_corrected/trajectory"
S = pd.read_csv(f"{G}/derived/immune_prs/scores_matrix.csv", dtype={"record_id": str})[["record_id"]]
cl = pd.read_csv(f"{G}/derived/prs_corrected/clean_data_4level_rich_with_resection_prs_corrected.csv", dtype={"record_id": str})
d = S.merge(cl[["record_id", "severity4", "age_onset_binned", "imaging_category", "eeg_any_abnormal", "resection"]], on="record_id", how="inner"); d["dr"] = d.severity4.isin([3, 4]).astype(int)
link = pd.read_csv(f"{ROOT}/outputs/rpdr_linkage/cohort_to_rpdr.csv", dtype=str)[["record_id", "EMPI"]].dropna().drop_duplicates("record_id")
dem = pd.read_csv(f"{ROOT}/prs_analysis_v1/02 Data from MGB 4-2026/PRS Data/ep343_040325153123794602_Dem.txt", sep="|", dtype=str, usecols=["EMPI", "Sex_At_Birth", "Gender_Legal_Sex", "Date_of_Birth"])
dem["female"] = dem.Sex_At_Birth.fillna(dem.Gender_Legal_Sex).fillna("").str.upper().str.startswith("F").astype(int); dem["dob"] = pd.to_datetime(dem.Date_of_Birth, errors="coerce")
d = d.merge(link, on="record_id", how="left").merge(dem[["EMPI", "female", "dob"]].drop_duplicates("EMPI"), on="EMPI", how="left")
pat = pd.read_csv(f"{TR}/patient.csv", dtype={"record_id": str}); d = d.merge(pat[["record_id", "parse_fail", "n_usable", "followup_years", "first_usable", "ilae3_overlap"]], on="record_id", how="left")
d["age_first"] = (pd.to_datetime(d.first_usable, errors="coerce") - d.dob).dt.days / 365.25
fq = pd.read_csv(f"{ROOT}/outputs/clean_data_freq.csv", dtype={"record_id": str})[["record_id", "age_onset_yrs"]]; d = d.merge(fq, on="record_id", how="left")
cp = pd.read_csv(f"{TR}/modelB_counting_process_v2.csv", dtype={"record_id": str}); d["modelB"] = d.record_id.isin(cp.record_id).astype(int); d["modelA"] = ((d.parse_fail == 0) & (d.n_usable >= 2) & (d.ilae3_overlap == 0)).astype(int); d["notes"] = d.parse_fail.notna().astype(int)
N = len(d); print("patients", N)
NAVY, B2, B3, B4, GREY, INK = "#14214B", "#3D5A9E", "#7F93BD", "#B9C4DA", "#D9DDE3", "#222B38"
def comp(var, levels, names, miss="Not recorded"):
    v = d[var]; out = [(nm, int((v == lv).sum())) for lv, nm in zip(levels, names)]; m = N - sum(n for _, n in out)
    if m: out.append((miss, m))
    return out
d["mri"] = d.imaging_category.replace("", np.nan)
BARS = [("Sex", comp("female", [1, 0], ["Female", "Male"])),
        ("Age at onset", comp("age_onset_binned", ["0-18", "18-33", "33-51", "51-87"], ["Before 18 y", "18-33 y", "33-51 y", "51 y or later"])),
        ("MRI", comp("mri", ["normal", "nonspecific", "HS", "other_lesion"], ["Normal", "Nonspecific", "Hippocampal sclerosis", "Other lesion"])),
        ("EEG", comp("eeg_any_abnormal", [1, 0], ["Abnormal", "Normal"])),
        ("Drug resistance", comp("dr", [1, 0], ["Drug-resistant", "Not drug-resistant"])),
        ("Resective surgery", comp("resection", [1, 0], ["Resection", "No resection"])),
        ("Clinic notes", [("Dated seizures (relapse model)", int(d.modelB.sum())), ("Notes, no dated seizure", int(d.notes.sum() - d.modelB.sum())), ("No notes", int(N - d.notes.sum()))])]
rows = [dict(kind="composition", variable=v, level=nm, n=("<5" if n < 5 else n), pct=("" if n < 5 else round(100 * n / N, 1))) for v, segs in BARS for nm, n in segs]
fig = plt.figure(figsize=(12.3, 5.3), dpi=220); ax = fig.add_axes([0.13, 0.04, 0.50, 0.90]); ax.set_xlim(0, N); ax.set_ylim(len(BARS) - 0.45, -0.75); ax.axis("off"); SH = [NAVY, B2, B3, B4, GREY]
for i, (v, segs) in enumerate(BARS):
    ax.text(-6, i, v, ha="right", va="center", fontweight="bold", color=NAVY, fontsize=10.5); x = 0
    for k, (nm, n) in enumerate(segs):
        col = GREY if nm in ("Not recorded", "No notes") else SH[min(k, 3)]; ax.barh(i, n, left=x, height=0.56, color=col, edgecolor="white", lw=1.2); tc = "white" if col in (NAVY, B2) else INK
        lab = f"{nm}\n{n} ({100 * n / N:.0f}%)"
        if n / N > 0.13: ax.text(x + n / 2, i, lab, ha="center", va="center", color=tc, fontsize=8.6, linespacing=1.05)
        elif n >= 5: ax.text(x + n / 2, i - 0.36, f"{nm} {n}", ha="center", va="bottom", color=INK, fontsize=7.6)
        x += n
ax.text(0, -0.62, f"Every bar is all {N} patients", color="#5B6675", fontsize=9, ha="left")
def hist(pos, x, bins, title, xl, clip=None):
    a = fig.add_axes(pos); x = x.dropna(); x = x.clip(upper=clip) if clip else x; c, e = np.histogram(x, bins=bins); a.bar(e[:-1], np.where(c < 5, 0, c), width=np.diff(e), align="edge", color=B2, edgecolor="white", lw=0.8)
    a.set_title(title, fontsize=10, fontweight="bold", color=NAVY, loc="left", pad=3); a.set_xlabel(xl, fontsize=8.5, labelpad=1); XL = xl; a.set_yticks([]); a.spines["left"].set_visible(False); a.tick_params(labelsize=8.5, length=2, pad=1)
    med, q1, q3 = x.median(), x.quantile(.25), x.quantile(.75); a.axvline(med, color=NAVY, lw=1.3, ls="--"); a.set_xlabel(f"{xl}; median {med:.0f} (IQR {q1:.0f}-{q3:.0f})", fontsize=8.5, labelpad=1)
    for lo_, hi_, n in zip(e[:-1], e[1:], c): rows.append(dict(kind="distribution", variable=title, level=f"{lo_:g}-{hi_:g}", n=("<5" if n < 5 else int(n)), pct=""))
    rows.append(dict(kind="distribution", variable=title, level="median (IQR); n", n=f"{med:.1f} ({q1:.1f}-{q3:.1f}); {len(x)}", pct=""))
hist([0.68, 0.60, 0.14, 0.30], d.age_onset_yrs, np.arange(0, 81, 10), "Age at onset", "years", 79.9); hist([0.85, 0.60, 0.14, 0.30], d.age_first, np.arange(10, 91, 10), "Age at first note", "years", 89.9)
hist([0.68, 0.10, 0.14, 0.30], d.followup_years[d.notes == 1], np.arange(0, 11.1, 1), "Follow-up in notes", "years", 10.99); hist([0.85, 0.10, 0.14, 0.30], d.n_usable[d.notes == 1], np.arange(0, 21, 2), "Notes per patient", "notes", 19.9)
F = f"{ROOT}/outputs/figures/immune_prs_77_cohort_mix.png"; fig.savefig(F); shutil.copy(F, "/path/to/scratch/slides_v2/f_cohort_mix.png"); pd.DataFrame(rows).to_csv(f"{ROOT}/outputs/immune_prs/77_cohort_mix.csv", index=False)
print(pd.DataFrame([r for r in rows if r["kind"] == "composition"]).to_string(index=False))
