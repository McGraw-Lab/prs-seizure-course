# AES 2026 presentation: analysis code

Code behind the talk "Predicting Seizure Control: The Role of Polygenic Risk Scores and ML in Clinical Management" (American Epilepsy Society Annual Meeting, 2026). The work is unpublished (Dhakal et al., in preparation); results may change before the paper.

## What is here

- [`scripts/`](scripts/): the analysis and figure scripts (R, Python, shell), numbered in the order they were written.
- [`SCRIPTS.md`](SCRIPTS.md): a one-line description of every script, grouped by stage.

## What is not here

- **No patient data.** Genotypes, clinic notes, per-patient tables and per-visit extractions are not in this repository and cannot be shared. The study used data under Mass General Brigham protocol 2021P001103 and Northwestern University protocol STU00224898.
- **No result tables, figures or slides.** Only code is posted at this stage; the script that assembles the slide deck is not included.
- The scripts read inputs from local paths (written here as placeholders such as `/path/to/project/...`) and will not run as posted without those inputs. They are shared so that the methods can be read exactly as they were run.

## Where to find the code for a slide

| Topic in the talk | Scripts |
|---|---|
| Polygenic score construction (GWAS summary statistics, LDpred2-auto, lassosum, scoring) | `01`–`15` |
| Patient mix of the analysis set | `77_cohort_mix.py` |
| Relapse and remission models; visit-state (two-state) model | `19`, `39c`–`39h` |
| Time to 12-month seizure freedom (sensitivity analysis) | `67_time_to_12mo_seizure_freedom.R`, `68a` |
| C index with and without the neutrophil-count score | `70_cindex_gain.R`, `70a`, `70b` |
| Calibration by third of the score; decision curves | `60_calibration_decision_curve.R`, `60a` |
| 24-month window, panel-null calibration, 2-year seizure freedom by third | `75`, `76` |
| From clinic note to model input; sensitivity to frequent seizures and inferred dates | `103a`–`104b`, `113b` |
| Model-implied relapse and remission curves; long-run odds of ongoing seizures | `123a`, `123b`, `124a`, `124b` |
| Undocumented seizures between visits: censoring and simulated seizure diary | `127b`, `129b`, `131a`–`131c` |
| Prediction of 1 year of seizure freedom; SHAP values | `136b`, `139b`, `142b` |
| Poster 3.243 figures | `146_poster_figures_aes2026_v2.py` |

See [`SCRIPTS.md`](SCRIPTS.md) for everything else.

## Software

R 4.4 (bigsnpr, survival, msm, data.table and others named in each script), Python 3.10 (pandas, numpy, matplotlib, python-pptx), plink2.

## Contact

McGraw Laboratory, Northwestern University: https://mcgrawcm.github.io/McGrawLab
