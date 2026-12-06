# Script index

Scripts are numbered in the order they were written. Each script is described in one line.


## 01–15: Score construction: GWAS summary statistics, LD reference, LDpred2-auto and lassosum weights, scoring

| Script | Purpose |
|---|---|
| [`01_download_sumstats.sh`](scripts/01_download_sumstats.sh) | Download GWAS Catalog summary statistics for the immune PRS panel. |
| [`01b_download_parallel.sh`](scripts/01b_download_parallel.sh) | Parallel version of 01. |
| [`02_harmonise_sumstats.R`](scripts/02_harmonise_sumstats.R) | Harmonise one GWAS Catalog summary-statistics file to the bigsnpr HapMap3+ map (1,444,196 variants) for LDpred2 / PRS-CS / lassosum. |
| [`02b_harmonise_available.sh`](scripts/02b_harmonise_available.sh) | Run 02 for every panel trait whose download is complete and that has no harmonised rds yet (safe to re-run). |
| [`03_ld_reference_1kg_eur.R`](scripts/03_ld_reference_1kg_eur.R) | LD reference for LDpred2 from 1000 Genomes EUR (503 samples, hg19 plink at /path/to/reference/magma/g1000_eur), restricted to the HapMap3+ variants, per chromosome, as the LDpred2 tutorial does with 1000G. |
| [`04_ldpred2_auto.R`](scripts/04_ldpred2_auto.R) | LDpred2-auto weights for one harmonised trait (02 output). |
| [`04b_ldpred2_available.sh`](scripts/04b_ldpred2_available.sh) | Run LDpred2-auto (04) for every harmonised trait without weights yet, N at a time with C cores each. |
| [`04c_ldpred2_list.sh`](scripts/04c_ldpred2_list.sh) | LDpred2-auto for an explicit list of traits (no overlap with a running 04b batch). |
| [`05_score_plink2.sh`](scripts/05_score_plink2.sh) | Score every weight file in derived/immune_prs/weights/ against the target HapMap3 subset with plink2 (sum of allele dosages x beta, missing genotypes imputed to the mean allele frequency, as prspipe's scorer does). |
| [`06_prscs.sh`](scripts/06_prscs.sh) | PRS-CS (auto; phi learned from the data) for one harmonised trait. |
| [`06b_prscs_available.sh`](scripts/06b_prscs_available.sh) | PRS-CS (06) for every harmonised trait without PRS-CS weights, one trait at a time with NT chromosome processes. |
| [`07_lassosum.R`](scripts/07_lassosum.R) | Lassosum weights for one harmonised trait, as in the corrected manuscript run. |
| [`07b_lassosum_available.sh`](scripts/07b_lassosum_available.sh) | Lassosum (07, system R + user library) for every harmonised trait without lassosum weights, one at a time with C cores. |
| [`08_assemble_scores.R`](scripts/08_assemble_scores.R) | Assemble all plink2 scores into one patient x score table for the EUR analysis set, standardised within that set. |
| [`09_associations.R`](scripts/09_associations.R) | Pre-registered association tests for every score in the matrix (08) against the four outcomes. |
| [`09b_summarise.py`](scripts/09b_summarise.py) | Console-style summary of a 09 association CSV. |
| [`10_run_all.sh`](scripts/10_run_all.sh) | Orchestrate the per-trait pipeline for every row of panel.csv whose summary statistics have finished downloading. |
| [`10b_run_parallel.sh`](scripts/10b_run_parallel.sh) | Parallel orchestrator (replaces the serial 10 for throughput on 16 cores). |
| [`11_finish_panel.sh`](scripts/11_finish_panel.sh) | End-of-batch orchestrator. Waits for the serial LDpred2 run (04c) and its retry pass (04f), then adds a second PRS-CS worker. |
| [`12_fig_panel.py`](scripts/12_fig_panel.py) | Figure for the immune/inflammatory PRS panel (09 output). |
| [`13_lead_sensitivity.R`](scripts/13_lead_sensitivity.R) | Sensitivity checks for leads from the interim/final 09 pass. |
| [`14_permutation_familywise.R`](scripts/14_permutation_familywise.R) | Empirical family-wise p for the best hit of the panel. |
| [`15_lead_vs_asm.R`](scripts/15_lead_vs_asm.R) | Is the neutrophil-count PRS lead mediated or confounded by ASM exposure? Uses the per-visit strict ASM table (320) to build per-patient mean ASM count, ever-exposure to each common ASM, and a note-level time-varying ASM. |

## 16–38: Neutrophil-count score: pathway partitions, survival data, propensity and balancing analyses, variant annotation

| Script | Purpose |
|---|---|
| [`16_neutrophil_pathway_sets.py`](scripts/16_neutrophil_pathway_sets.py) | Gene-set partition of the neutrophil-count LDpred2-auto PRS ('pathway PRS' for the 09/13 lead). |
| [`16b_neutrophil_partition_tests.R`](scripts/16b_neutrophil_partition_tests.R) | Partition tests for the neutrophil-count LDpred2-auto PRS using the 16 gene sets. |
| [`16c_fig_partition.py`](scripts/16c_fig_partition.py) | Figure for the neutrophil-count PRS gene-set partition (16b). |
| [`17_celltype_specificity.py`](scripts/17_celltype_specificity.py) | Cell-type expression specificity from the Siletti et al. |
| [`17b_sharper_sets.py`](scripts/17b_sharper_sets.py) | Sharper partitions of the neutrophil-count PRS. |
| [`17e_fig_sharper.py`](scripts/17e_fig_sharper.py) | Figure for the sharper partitions of the neutrophil-count PRS. |
| [`18_mr_neutrophil_epilepsy.R`](scripts/18_mr_neutrophil_epilepsy.R) | Two-sample MR context for the neutrophil lead. |
| [`19_neutrophil_survival_data.R`](scripts/19_neutrophil_survival_data.R) | Data for the neutrophil-PRS visualisation. |
| [`19b_fig_neutrophil_survival.py`](scripts/19b_fig_neutrophil_survival.py) | Figures for the neutrophil-count PRS lead. |
| [`20_neutrophil_modelA_data.R`](scripts/20_neutrophil_modelA_data.R) | Data for the Model A (visit-report two-state CTMC) visualisation of the neutrophil-count PRS lead. |
| [`20b_fig_neutrophil_modelA.py`](scripts/20b_fig_neutrophil_modelA.py) | Model A (visit-report CTMC) figure for the neutrophil-count PRS lead. |
| [`21_modelB_lsd_v2_rerun.R`](scripts/21_modelB_lsd_v2_rerun.R) | Pre-registered outcome 2. |
| [`22_cbc_in_notes_feasibility.py`](scripts/22_cbc_in_notes_feasibility.py) | Feasibility of a measured-blood-count test of the neutrophil-PRS lead. |
| [`23_note_cbc_extract.py`](scripts/23_note_cbc_extract.py) | Extract blood-count values written into the EP343 ambulatory notes for the instrument check of the neutrophil-count PRS. |
| [`23b_instrument_check.R`](scripts/23b_instrument_check.R) | Instrument check — does the neutrophil-count PRS predict note-recorded absolute neutrophil counts in our patients? Primary. |
| [`23c_fig_instrument.py`](scripts/23c_fig_instrument.py) | Figure for the instrument check (23b). |
| [`24_effect_modification.R`](scripts/24_effect_modification.R) | Effect modification of the neutrophil-count PRS lead. |
| [`24b_fullest_adjustment.R`](scripts/24b_fullest_adjustment.R) | The neutrophil lead on the corrected Model B build (v2, DR) under successively fuller adjustment, for the paper's covariate review. |
| [`24c_fig_effect_modification.py`](scripts/24c_fig_effect_modification.py) | Forest of the neutrophil-count PRS effect by subgroup (24). |
| [`25_fig_methods_overview.py`](scripts/25_fig_methods_overview.py) | Methods figures for the neutrophil-PRS paper. |
| [`25m_fig1_manuscript.py`](scripts/25m_fig1_manuscript.py) | MANUSCRIPT copy of 25 (Figure 1). |
| [`26_clinical_utility.R`](scripts/26_clinical_utility.R) | Clinical utility of the neutrophil-count PRS. |
| [`26b_fig_clinical_utility.py`](scripts/26b_fig_clinical_utility.py) | Clinical-utility figure / slide (16:9) for the neutrophil-count PRS (26). |
| [`27_slides_stat_detail.py`](scripts/27_slides_stat_detail.py) | 16:9 slide figures with the statistical detail of Models A and B for the presentation. |
| [`28_fig_two_hypotheses.py`](scripts/28_fig_two_hypotheses.py) | Manuscript Figure 2. |
| [`29_full_covariates.R`](scripts/29_full_covariates.R) | Both hypotheses under ONE full covariate set for every outcome column, corrected Model B build (v2). |
| [`30_robustness_forest.R`](scripts/30_robustness_forest.R) | Data for the manuscript robustness forest (Fig 4B). |
| [`31_fig4_composite.py`](scripts/31_fig4_composite.py) | Manuscript Figure 4 — validation, robustness and subgroups for the neutrophil-count PRS (corrected build v2). |
| [`31b_fig4_composite_ps.py`](scripts/31b_fig4_composite_ps.py) | 31b (copy of 31 with panel E added, 2026-11-24). |
| [`32_mediation_anc.R`](scripts/32_mediation_anc.R) | Exploratory mediation analysis. |
| [`33_neutrophil_biology_sets.py`](scripts/33_neutrophil_biology_sets.py) | Neutrophil-biology partition of the neutrophil-count LDpred2-auto PRS. |
| [`33b_neutrophil_biology_tests.R`](scripts/33b_neutrophil_biology_tests.R) | 33b. |
| [`33c_fig_neutrophil_biology.py`](scripts/33c_fig_neutrophil_biology.py) | Forest of the neutrophil-biology partition (33b_partition.csv). |
| [`33d_neutrophil_gwas_loci_genes.py`](scripts/33d_neutrophil_gwas_loci_genes.py) | Describe the neutrophil-count GWAS loci used in the locus split of script 33. |
| [`34_neutrophil_per_locus.R`](scripts/34_neutrophil_per_locus.R) | Per-locus analysis of the neutrophil-count LDpred2-auto PRS. |
| [`34b_per_locus_permutation.R`](scripts/34b_per_locus_permutation.R) | 34b (post hoc calibration of 34). |
| [`35_chromatin_annotation.py`](scripts/35_chromatin_annotation.py) | Chromatin annotation of the weighted SNPs of the neutrophil-count PRS (no outcome data). |
| [`35b_chromatin_partition_tests.R`](scripts/35b_chromatin_partition_tests.R) | Outcome tests for the chromatin partition of the neutrophil-count PRS (sets from 35;). |
| [`35c_fig_chromatin.py`](scripts/35c_fig_chromatin.py) | Forest figure for the chromatin partition of the neutrophil-count PRS (35b_partition.csv). |
| [`36_ps_neutrophil.R`](scripts/36_ps_neutrophil.R) | Covariate-balancing (propensity-score) analysis of the neutrophil-count LDpred2-auto PRS, drug-resistant patients, both outcomes. |
| [`36b_ps_leave_out.R`](scripts/36b_ps_leave_out.R) | 36b (post hoc, after 36): which covariates attenuate the relapse estimate. |
| [`36c_fig_ps.py`](scripts/36c_fig_ps.py) | Forest figure for the covariate-balancing analysis of the neutrophil-count PRS (36, 36b). |
| [`37_ps_neutrophil_primary.R`](scripts/37_ps_neutrophil_primary.R) | 37 (copy of 36 with the covariate set revised). |
| [`38a_alphagenome_scoring.py`](scripts/38a_alphagenome_scoring.py) | AlphaGenome (Avsec et al 2025) variant scoring of the neutrophil-count PRS. |
| [`38b_alphagenome_effects.py`](scripts/38b_alphagenome_effects.py) | Per-SNP AlphaGenome effect measures for the neutrophil-count PRS universe. |
| [`38c_alphagenome_partition_tests.R`](scripts/38c_alphagenome_partition_tests.R) | Outcome tests for the AlphaGenome variant-effect partition of the neutrophil-count PRS. |
| [`38d_fig_alphagenome.py`](scripts/38d_fig_alphagenome.py) | Figure for the AlphaGenome variant-effect partition of the neutrophil-count PRS (reads outputs/immune_prs/38c_partition.csv). |

## 39–45: Visit-state (two-state) models, relapse and remission, drug resistance, seizure frequency, figures

| Script | Purpose |
|---|---|
| [`39_full_coefficients_dr_timeline.R`](scripts/39_full_coefficients_dr_timeline.R) | Full coefficient tables for the longitudinal neutrophil-PRS models, and drug resistance (DR) over time. |
| [`39b_fig_dr_timeline.py`](scripts/39b_fig_dr_timeline.py) | Drug resistance over time in Models A and B, and the neutrophil-PRS effect within drug-resistant and other patients. |
| [`39c_modelA_identification_prs_by_process.R`](scripts/39c_modelA_identification_prs_by_process.R) | Why the visit-state model (Model A) failed with the full covariate set, and the neutrophil-PRS effect on relapse, remission and time ongoing in models that include drug resistance (DR), with and without a PRS x DR intera. |
| [`39d_prs_vs_dr_rates.R`](scripts/39d_prs_vs_dr_rates.R) | Data for the figure contrasting the neutrophil-count PRS and drug resistance (DR) in the visit-state model. |
| [`39e_fig_prs_vs_dr.py`](scripts/39e_fig_prs_vs_dr.py) | The neutrophil-count PRS and drug resistance act on different transitions of the visit-state model. |
| [`39f_patient_timelines.py`](scripts/39f_patient_timelines.py) | Observed visit-state timelines for every patient in the four corner groups. |
| [`39g_fig_prs_vs_dr_forest.py`](scripts/39g_fig_prs_vs_dr_forest.py) | Simple forest version of the PRS vs drug-resistance contrast. |
| [`39h_efigures_prs_dr.py`](scripts/39h_efigures_prs_dr.py) | The two combined figures for the supplement. |
| [`40_asm_treatment_rates.R`](scripts/40_asm_treatment_rates.R) | Antiseizure-medication (ASM) changes and the relapse and remission rates. |
| [`41a_new_asm_episodes.py`](scripts/41a_new_asm_episodes.py) | Episodes of a newly started antiseizure medication (ASM) and time to 12-month seizure freedom. |
| [`41b_new_asm_response.R`](scripts/41b_new_asm_response.R) | Response to a newly started ASM. |
| [`41c_new_asm_weighted_descriptive.R`](scripts/41c_new_asm_weighted_descriptive.R) | 41c (post hoc, descriptive): the pre-specified rule for analysis 41 sent every comparison to 'descriptive only' (12 events in 92 episodes). |
| [`41d_fig_new_asm.py`](scripts/41d_fig_new_asm.py) | Cumulative probability of completing 12 seizure-free months after a newly started ASM (descriptive;). |
| [`42a_seizure_frequency_feasibility.py`](scripts/42a_seizure_frequency_feasibility.py) | Feasibility count for the seizure-frequency trajectory analysis. |
| [`42b_seizure_frequency_panel.py`](scripts/42b_seizure_frequency_panel.py) | Visit-level seizure-frequency read-out for the trajectory analysis. |
| [`42c_seizure_frequency_models.R`](scripts/42c_seizure_frequency_models.R) | Seizure-frequency trajectory analysis. |
| [`42d_fig_seizure_frequency.py`](scripts/42d_fig_seizure_frequency.py) | Seizure-frequency level and the neutrophil-count PRS. |
| [`42e_fig_multistate.py`](scripts/42e_fig_multistate.py) | The 3-state seizure-frequency model (42c multistate check) as a diagram. |
| [`42f_multistate_separate_steps.R`](scripts/42f_multistate_separate_steps.R) | 3-state seizure-frequency model with the PRS and drug-resistance effects estimated separately for each of the four transitions. |
| [`42g_fig_multistate_separate.py`](scripts/42g_fig_multistate_separate.py) | Three-state seizure-frequency model with the PRS and drug-resistance rate ratios estimated separately on each transition (42f). |
| [`44_joint_leukocyte_scores.R`](scripts/44_joint_leukocyte_scores.R) | Joint model of the four leukocyte-count PRS (neutrophil, lymphocyte, monocyte, eosinophil). |

## 46–58: Energy-metabolism panel, sensitivity analyses, figures

| Script | Purpose |
|---|---|
| [`46_energy_panel.R`](scripts/46_energy_panel.R) | Energy / metabolic-failure score panel. |
| [`46a_download_energy_sumstats.sh`](scripts/46a_download_energy_sumstats.sh) | 46a (copy of 01 for panel_energy.csv). |
| [`46b_assemble_energy_scores.R`](scripts/46b_assemble_energy_scores.R) | Assemble the energy / metabolic panel scores for the 307-patient European analysis set. |
| [`46c_chain.sh`](scripts/46c_chain.sh) | After the downloads finish, harmonise the remaining energy-panel traits, run LDpred2-auto serially (14 cores), score, assemble. |
| [`46d_chain_8scores.sh`](scripts/46d_chain_8scores.sh) | 46d (copy of 46c without the three glycaemic traits). |
| [`46e_pyruvate_followup.R`](scripts/46e_pyruvate_followup.R) | Follow-up of the pyruvate-score association. |
| [`46e_score_subsets.sh`](scripts/46e_score_subsets.sh) | 46e (scores): subset versions of the pyruvate LDpred2-auto score (weights not refitted). |
| [`47_partial_r2.R`](scripts/47_partial_r2.R) | Partial pseudo-R2 of each covariate in the paper's longitudinal models. |
| [`48_mtdna_followup.R`](scripts/48_mtdna_followup.R) | Follow-up of the adjusted mtDNA copy-number score. |
| [`48a_mtdna_sets.py`](scripts/48a_mtdna_sets.py) | Variant sets for the partition of the adjusted mtDNA copy-number score. |
| [`48b_score_subsets.sh`](scripts/48b_score_subsets.sh) | Subset versions of the adjusted mtDNA copy-number LDpred2-auto score (weights not refitted). |
| [`49a_slide_figures.py`](scripts/49a_slide_figures.py) | Figures for the revised talk deck (v2). |
| [`50_partition_symmetric.R`](scripts/50_partition_symmetric.R) | Partition analyses of the neutrophil-count PRS on a symmetric outcome grid. |
| [`51_robustness_occupancy_spline.R`](scripts/51_robustness_occupancy_spline.R) | (a) robustness rows for time with ongoing seizures in drug-resistant patients, mirroring script 30 (Figure 4C) for the second outcome. |
| [`52a_slide_forests.py`](scripts/52a_slide_forests.py) | Forest plots and small diagrams for talk deck v3. |
| [`53a_finemap_classes.py`](scripts/53a_finemap_classes.py) | Fine-mapped neutrophil-count variants (Vuckovic 2020, FINEMAP posterior probabilities > 0.001), their chromatin class by own position, their marginal GWAS effect, and genotype dosages for the analysis set. |
| [`53b_finemap_partition.R`](scripts/53b_finemap_partition.R) | Fine-mapping-informed split of the neutrophil-count score. |
| [`54_progenitor_genes_druggability.py`](scripts/54_progenitor_genes_druggability.py) | Genes near fine-mapped neutrophil-count variants that lie in progenitor-only chromatin, with drug-gene interactions. |
| [`55_trial_translation.R`](scripts/55_trial_translation.R) | Translating the natalizumab phase 2 trial (French 2021) into our model quantities, and projections under stated assumptions. |
| [`56_inflammatory_composite.R`](scripts/56_inflammatory_composite.R) | Joint model and equal-weight composites of the inflammatory scores, with a selection-aware permutation. |
| [`57_elastic_net_panel.R`](scripts/57_elastic_net_panel.R) | Elastic net with nested cross-validation over the 25 immune scores. |
| [`58_prediction_ceiling.R`](scripts/58_prediction_ceiling.R) | What the neutrophil-score effect sizes imply for individual prediction. |

## 59–79: AES 2026 talk analyses: concordance, calibration and decision curves, time to seizure freedom, 2-year probabilities, cohort mix

| Script | Purpose |
|---|---|
| [`59a_prediction_figure.py`](scripts/59a_prediction_figure.py) | Figure for the individual-prediction slide of the AES deck (59). |
| [`60_calibration_decision_curve.R`](scripts/60_calibration_decision_curve.R) | Calibration within thirds of the neutrophil-count score and decision curves. |
| [`60a_fig_calibration_dca.py`](scripts/60a_fig_calibration_dca.py) | Figure for the calibration and decision-curve analysis (script 60). Top row: observed and predicted risk by third of the neutrophil-count score. |
| [`61a_prediction_figure_benchmarks.py`](scripts/61a_prediction_figure_benchmarks.py) | As 59a (kept), with published benchmarks added. |
| [`62a_benchmark_ladder.py`](scripts/62a_benchmark_ladder.py) | Discrimination (C index or AUC) of polygenic scores in neurology and other fields, set beside the neutrophil-count PRS of this study. |
| [`67_time_to_12mo_seizure_freedom.R`](scripts/67_time_to_12mo_seizure_freedom.R) | Time from first determinable note to first 12-month seizure freedom, Cox PH, per SD of PRS. |
| [`68a_sens_forest_with_12mo.py`](scripts/68a_sens_forest_with_12mo.py) | Sensitivity and subgroup forest of 52a with one added row, the alternative outcome of analysis 67 (time from entry to first 12-month seizure freedom, Cox;). |
| [`70_cindex_gain.R`](scripts/70_cindex_gain.R) | C index of the clinical model with and without the neutrophil-count PRS, relapse and time with ongoing seizures. |
| [`70a_fig_cindex_gain.py`](scripts/70a_fig_cindex_gain.py) | Figure for the C-index slide. Out-of-fold C index of the clinical model and of the clinical model plus the neutrophil-count PRS, for relapse and for time with ongoing seizures, in drug-resistant and in all patients, with. |
| [`70b_benchmark_ladder_observed.py`](scripts/70b_benchmark_ladder_observed.py) | Benchmark ladder of 62a (kept) with the rows for this study changed from values implied by the effect size to C indexes observed in our data for the neutrophil-count PRS alone (analysis 70;). |
| [`75_window24_and_group_proportions.R`](scripts/75_window24_and_group_proportions.R) | (a) time to first 24-month seizure freedom (as 67 with a longer window). |
| [`76_calibration_and_2y_probability.R`](scripts/76_calibration_and_2y_probability.R) | (A) calibration of the from-entry Cox test for 12- and 24-month seizure freedom. |
| [`77_cohort_mix.py`](scripts/77_cohort_mix.py) | Patient mix of the 307-patient analysis set for one talk slide. |

## 92–96: Antiseizure-medication count as a time-varying covariate; concordance with the count; talk figure of categories and dynamics

| Script | Purpose |
|---|---|
| [`92_asm_timevarying_both_models.R`](scripts/92_asm_timevarying_both_models.R) | Strict ASM count as a time-varying covariate in the recurrent-event Cox model and the two-state Markov model, in all patients, drug-resistant patients and not-drug-resistant patients. |
| [`92b_fig_asm_timevarying.py`](scripts/92b_fig_asm_timevarying.py) | One-slide figure for the time-varying ASM count analysis. |
| [`92c_efig_asm_timevarying.py`](scripts/92c_efig_asm_timevarying.py) | Portrait version of the time-varying ASM count figure, for the manuscript supplement. |
| [`94_fig_categories_dynamics.py`](scripts/94_fig_categories_dynamics.py) | Talk figure with synthetic patients: clinical category over time beside two measures of seizure dynamics. |
| [`96_cindex_asm.R`](scripts/96_cindex_asm.R) | C index with the strict ASM count added to the clinical model, with and without the neutrophil-count PRS. |

## 103–106: Audit of the path from clinic note to model input; sensitivity to frequent seizures and inferred dates

| Script | Purpose |
|---|---|
| [`103a_audit_extraction_records.py`](scripts/103a_audit_extraction_records.py) | Audit of the per-note extraction as it feeds the models. |
| [`103b_audit_model_inputs.py`](scripts/103b_audit_model_inputs.py) | Audit of how panel rows become model inputs. |
| [`103c_audit_frequency_dates.py`](scripts/103c_audit_frequency_dates.py) | Audit of frequency categories and last-seizure dates in the extracted records. |
| [`103d_audit_date_stated_vs_inferred.py`](scripts/103d_audit_date_stated_vs_inferred.py) | Is the last-seizure date stated in the note or inferred by the model (for example from a frequency)? Proxy. |
| [`104a_frequency_flags_stated_dates.py`](scripts/104a_frequency_flags_stated_dates.py) | Inputs for the sensitivity analyses of the relapse model: frequency flags per patient and stated-date flags per note-day. |
| [`104b_relapse_sensitivity_frequency.R`](scripts/104b_relapse_sensitivity_frequency.R) | Pre-specified sensitivity analyses of the relapse model to frequent seizures and inferred dates. |
| [`106a_fig_sensitivity_frequency.py`](scripts/106a_fig_sensitivity_frequency.py) | Forest figure of the sensitivity analyses to frequent seizures and inferred dates. |

## 107–115: Frequency at the index visit, emulation analyses, visit windows and visit spacing

| Script | Purpose |
|---|---|
| [`107a_index_visit_frequency.py`](scripts/107a_index_visit_frequency.py) | Frequency category per note-day (highest among epileptic records) for the trial emulation. |
| [`107b_trial_emulation.R`](scripts/107b_trial_emulation.R) | Trial emulation in the discovery cohort. |
| [`108b_trial_emulation_seizure_free.R`](scripts/108b_trial_emulation_seizure_free.R) | Trial emulation from a seizure-free index visit. |
| [`109b_recurrent_event_emulation.R`](scripts/109b_recurrent_event_emulation.R) | Recurrent-event emulation and plasmode trial simulation. |
| [`110a_fig_trial_emulation.py`](scripts/110a_fig_trial_emulation.py) | Figure for a back-up slide of the trial-emulation and simulation results. |
| [`111a_numeric_rates.py`](scripts/111a_numeric_rates.py) | Numeric seizure rate per note-day (highest among epileptic records with a numeric reported frequency), seizures per 28 days, for the frequency-change analysis. |
| [`111b_windows_and_frequency_change.R`](scripts/111b_windows_and_frequency_change.R) | Relapse hazard by time since the last seizure (Part A) and change in seizure frequency from a baseline visit (Part B). |
| [`112a_fig_windows_frequency_change.py`](scripts/112a_fig_windows_frequency_change.py) | Figure for a back-up slide on relapse hazard by time since the last seizure and change in seizure frequency. |
| [`113b_relapse_drop_frequent_windows.R`](scripts/113b_relapse_drop_frequent_windows.R) | Relapse-model sensitivity: remove person-time (and relapses) between consecutive determinable visits that both show ongoing, frequent seizures. |
| [`114a_fig_relapse_visit_spacing.py`](scripts/114a_fig_relapse_visit_spacing.py) | Figures on the sensitivity of the relapse model to frequent seizures, visit spacing and inferred dates. |
| [`115b_within_frequent_seizure_patients.R`](scripts/115b_within_frequent_seizure_patients.R) | Primary relapse and time-ongoing models within patients with frequent seizures. |

## 116–120: Epilepsy duration and age in the relapse and visit-state models

| Script | Purpose |
|---|---|
| [`116b_duration_in_dynamic_models.R`](scripts/116b_duration_in_dynamic_models.R) | Duration of epilepsy and duration of uncontrolled seizures in the dynamic models. |
| [`117b_age_at_entry_sensitivity.R`](scripts/117b_age_at_entry_sensitivity.R) | Age at the first determinable visit as a sensitivity covariate in the four primary cells. |
| [`118a_fig_duration_dynamic_models.py`](scripts/118a_fig_duration_dynamic_models.py) | Figure for a back-up slide on duration of epilepsy / uncontrolled seizures in the dynamic models. |
| [`119b_age_time_varying.R`](scripts/119b_age_time_varying.R) | Age at entry versus current age versus (age at entry + time since entry) in the relapse Cox model and the Markov panel model. |
| [`120a_fig_age_time_varying.py`](scripts/120a_fig_age_time_varying.py) | Figure for a back-up slide on age at entry versus current age versus time since entry. |

## 121–132: Model-implied curves for the visit-state and relapse models; undocumented seizures between visits and the bracket

| Script | Purpose |
|---|---|
| [`121a_fig_markov_merged.py`](scripts/121a_fig_markov_merged.py) | One figure for the merged two-state Markov slide of the AES deck. |
| [`121b_markov_curves_all_patients.R`](scripts/121b_markov_curves_all_patients.R) | Curves for the merged Markov slide of the AES deck. |
| [`122a_fig_progenitor_forest.py`](scripts/122a_fig_progenitor_forest.py) | Compact forest for the combined 'measured counts and progenitor regions' slide of AES deck v32. |
| [`123a_fig_markov_merged_v2.py`](scripts/123a_fig_markov_merged_v2.py) | Figure for the reworked slide 18 of AES deck v33. |
| [`123b_markov_curves_dr_levels.R`](scripts/123b_markov_curves_dr_levels.R) | Data for the reworked slide 18 of AES deck v33. |
| [`124a_fig_cox_merged.py`](scripts/124a_fig_cox_merged.py) | Figure for the reworked slide 17 of AES deck v34, in the style of slide 18 (123a). |
| [`124b_cox_curves.R`](scripts/124b_cox_curves.R) | Curves and hazard ratios for the reworked slide 17 of AES deck v34. |
| [`125a_fig_cox_merged_frequency.py`](scripts/125a_fig_cox_merged_frequency.py) | Copy of 124a for the slide that follows slide 17 in AES deck v35. |
| [`125b_cox_curves_frequency_exclusion.R`](scripts/125b_cox_curves_frequency_exclusion.R) | Cox models of 124b after excluding patients with frequent seizures. |
| [`126a_fig_cox_merged_excl_weekly.py`](scripts/126a_fig_cox_merged_excl_weekly.py) | Copy of 124a for slide 18 of AES deck v36. |
| [`126b_cox_curves_excl_weekly.R`](scripts/126b_cox_curves_excl_weekly.R) | Cox models of 124b after excluding patients with a seizure-frequency category of weekly or daily at any note-day. |
| [`127b_undocumented_seizures.R`](scripts/127b_undocumented_seizures.R) | Undocumented seizures between visits. |
| [`128a_fig_undocumented_seizures.py`](scripts/128a_fig_undocumented_seizures.py) | Pictorial figure for the undocumented-seizures slide of AES deck v37. |
| [`129b_rate_under_censoring.R`](scripts/129b_rate_under_censoring.R) | Seizure-rate models. |
| [`130a_fig_undocumented_seizures_v2.py`](scripts/130a_fig_undocumented_seizures_v2.py) | 128a (kept) with the rate models under the censoring regimes (129b) added to the forest, for AES deck v38. |
| [`131a_build_bracket_datasets.R`](scripts/131a_build_bracket_datasets.R) | Shared patient-level inputs for the bracket analyses. |
| [`131b_asm_balancing_bracket.R`](scripts/131b_asm_balancing_bracket.R) | ASM count, covariate balancing and discrimination under the bracket. |
| [`131c_partition_bracket.R`](scripts/131c_partition_bracket.R) | Chromatin-accessibility and AlphaGenome partitions of the neutrophil-count PRS under the bracket. |
| [`131d_fig_asm_bracket.py`](scripts/131d_fig_asm_bracket.py) | ASM-count figure of 92b (kept) with the Cox columns replaced by the bracket (131b). |
| [`131e_fig_balance_bracket.py`](scripts/131e_fig_balance_bracket.py) | Forest for the covariate-balancing slide under the bracket (131b), replacing f_balance.png of 52a (kept). |
| [`131f_benchmark_ladder_bracket.py`](scripts/131f_benchmark_ladder_bracket.py) | 70b (kept) with the two relapse rows of this study replaced by the bracket (131b). |
| [`131g_fig_progenitor_bracket.py`](scripts/131g_fig_progenitor_bracket.py) | Forest of 122a (kept) for the combined counts-and-progenitor slide, with the relapse column replaced by the bracket (131c). |

## 133–143: Prediction of 1 year of seizure freedom from a seizure-free visit

| Script | Purpose |
|---|---|
| [`133a_fig_predict_seizure_free.py`](scripts/133a_fig_predict_seizure_free.py) | Figure for the prediction slide (133b). |
| [`133b_predict_seizure_free_1y.R`](scripts/133b_predict_seizure_free_1y.R) | Prediction of remaining seizure-free for 1 year from a seizure-free visit. |
| [`135a_fig_predict_seizure_free_known.py`](scripts/135a_fig_predict_seizure_free_known.py) | 133a (kept) for the model restricted to visits with a known last seizure date (135b). |
| [`135b_predict_seizure_free_1y_known.R`](scripts/135b_predict_seizure_free_1y_known.R) | 133b (kept) restricted to seizure-free visits at which the time since the last seizure is known. |
| [`136a_fig_predict_seizure_free_revised.py`](scripts/136a_fig_predict_seizure_free_revised.py) | 135a (kept) for the revised prediction model (136b). |
| [`136b_predict_seizure_free_1y_revised.R`](scripts/136b_predict_seizure_free_1y_revised.R) | Revised prediction model. |
| [`138a_fig_scenarios.py`](scripts/138a_fig_scenarios.py) | Patient-scenario figure for the prediction model (138b). |
| [`138b_scenario_predictions.R`](scripts/138b_scenario_predictions.R) | Patient-scenario display of the prediction model of 136b. |
| [`139a_fig_predict_sources.py`](scripts/139a_fig_predict_sources.py) | 136a (kept) with panel E redrawn. |
| [`139b_model_learned.R`](scripts/139b_model_learned.R) | What the revised prediction model (136b) learned. |
| [`140a_fig_predict_combined.py`](scripts/140a_fig_predict_combined.py) | Left-hand figure of the combined prediction slide of AES deck v48. |
| [`141a_fig_markov_simple.py`](scripts/141a_fig_markov_simple.py) | 123a (kept) reduced to panels A-C for the simplified deck v49. |
| [`141b_fig_dated_seizures_simple.py`](scripts/141b_fig_dated_seizures_simple.py) | 130a (kept) with the forest reduced to three rows. |
| [`141c_fig_asm_simple.py`](scripts/141c_fig_asm_simple.py) | 131d (kept) reduced for the simplified deck v49. |
| [`141d_benchmark_ladder_simple.py`](scripts/141d_benchmark_ladder_simple.py) | 131f (kept) with 12 rows in place of 23, for the simplified deck v49. |
| [`142a_fig_predict_shap.py`](scripts/142a_fig_predict_shap.py) | 140a (kept) with the odds-ratio panel replaced by per-visit SHAP values (top six predictors) and the share of attribution by data source (142b). |
| [`142b_shap_linear.R`](scripts/142b_shap_linear.R) | Exact SHAP values of the revised prediction model. |
| [`143a_fig_predict_shap_wide.py`](scripts/143a_fig_predict_shap_wide.py) | Wide version of the prediction figure for AES deck v51. |

## 145–146: Poster figures

| Script | Purpose |
|---|---|
| [`145_poster_figures_aes2026.py`](scripts/145_poster_figures_aes2026.py) | Figures for the AES 2026 poster (3.243), drawn at poster scale (22-pt base font for a 16.6-in column) from aggregate results already in the repository. |
| [`146_poster_figures_aes2026_v2.py`](scripts/146_poster_figures_aes2026_v2.py) | Figures for the second draft of the AES 2026 poster. |

## 80: Talk utilities

| Script | Purpose |
|---|---|
| [`80a_make_qr.py`](scripts/80a_make_qr.py) | QR code for the last content slide of the AES deck. |
