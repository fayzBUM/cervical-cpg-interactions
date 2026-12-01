# CpG–CpG interactions in cervical epigenetic age prediction

R code for the study:

> [Author], Kiani Y.S. *Do CpG–CpG interactions improve epigenetic age prediction in normal cervical tissue? A leakage-controlled evaluation with positive controls.* (submitted to *Computational Biology and Chemistry*)

The analysis compares linear (Ridge, LASSO, Elastic Net) and tree-based (Random Forest, LightGBM, XGBoost) age predictors in 197 normal cervical methylation samples, tests SHAP interaction values against null models, ablation and a repeated positive control, audits sources of data leakage (including ComBat batch correction with an age covariate), and compares results with whole blood and cervical tumours.

## Data

All data are public. No data files are included in this repository.

| Dataset | Source | Tissue | Platform |
|---|---|---|---|
| GSE30758 | GEO | Normal cervical smears | Illumina 27K |
| GSE20080 | GEO | Cervical smears (normal + dysplasia) | Illumina 27K |
| GSE30759 | GEO | Normal and cancerous cervical tissue | Illumina 27K |
| GSE40279 | GEO | Whole blood | Illumina 450K |
| TCGA-CESC | UCSC Xena | Cervical tumours | Illumina 450K |

### How the data were obtained

The three cervical datasets were downloaded from GEO with GEOquery (`P0_get_geo_data.R`, 11 June 2026). The blood and tumour files were downloaded manually from the websites below:

| File | Source |
|---|---|
| `GSE40279_series_matrix.txt.gz`, `GSE40279_sample_key.txt.gz`, `GSE40279_average_beta.txt.gz` | GEO, GSE40279 (series matrix and supplementary files); downloaded 15 June 2026 |
| `TCGA.CESC.sampleMap_HumanMethylation450.gz`, `TCGA.CESC.sampleMap_CESC_clinicalMatrix` | UCSC Xena (https://xenabrowser.net/), TCGA Cervical Cancer (CESC) cohort; downloaded 11 June 2026 |

### Data preparation (`R/data_preparation/`)

These scripts turn the downloads into the processed files that the analysis starts from. Run them in order, from the folder that holds the downloads:

| Script | Makes |
|---|---|
| `P0_get_geo_data.R` | `GSE*_beta_matrix.csv` (beta values) and `GSE*_metadata.csv` (sample annotations: age, HPV status, outcome) for the three cervical datasets, via GEOquery |
| `P1_make_cervical_clean.R` | `GSE30758_clean.rds`, `GSE20080_clean.rds`, `GSE30759_clean.rds` (all 263 samples, with ages) and `merged_combat_clean.rds` |
| `P2_make_external_clean.R` | `gse40279_clean.rds` and `tcga_clean.rds` (blood and tumour sample IDs and ages) |
| `../07a_rebuild_external.R` | `gse40279_27k_overlap.rds` and `tcga_27k_overlap.rds` (all probes shared with the 27K array) |

Notes:
- The non-normal samples (18 GSE20080 dysplasia cases and 48 GSE30759 cancers) are removed in `00_common.R`, which leaves the 197 normal samples.
- `merged_combat_clean.rds` holds ComBat-corrected values (corrected with age as a covariate), but the analysis uses only its ages. The corrected values leak age, as shown in `02_leakage_audit.R` and `02c_mechanism_tests.R`. Missing values are imputed once, in `00_common.R`, from the methylation values only.

### Processed input files

The processed files are also deposited on Zenodo with the code (https://doi.org/10.5281/zenodo.24706801), so the analysis can be rerun without the downloads or the preparation step:

| File | Contents | Used by |
|---|---|---|
| `GSE30758_clean.rds`, `GSE20080_clean.rds`, `GSE30759_clean.rds` | Beta-value matrices (27K CpGs × samples) with ages | `00_common.R`, `07a` |
| `merged_combat_clean.rds` | Sample ages (only the ages are used) | `00_common.R` |
| `GSE30759_metadata.csv`, `GSE20080_metadata.csv` | GEO sample annotations (cancer and dysplasia status) | `00_common.R` |
| `gse40279_27k_overlap.rds`, `tcga_27k_overlap.rds` | Blood and tumour beta values for CpGs on the 27K array, with ages | `07`, `07b` |

## Requirements

R 4.4.3 with: `limma`, `glmnet`, `xgboost`, `lightgbm`, `randomForest`, `caret`, `impute`, `sva`, `GEOquery`, `clusterProfiler`, `org.Hs.eg.db`, `data.table`, `R.utils`, `ggplot2`.

## How to run

Put the scripts and the data files in one folder, set it as the working directory in R, and run the scripts in the order below (each loads `00_common.R`, which builds the 197-sample set and checks the sample counts). `run_all.R` runs the main cervical analyses, each in a fresh R process, and saves all output to `run_all_log.txt`.

| Script | Purpose | Paper section |
|---|---|---|
| `00_common.R` | Loads data, excludes cancer and dysplasia samples, shared functions | 2.1–2.3 |
| `01_primary_cv.R` | Primary Elastic Net vs XGBoost comparison with baselines (197 and 182 samples) | 3.1 |
| `06_six_models.R` | Six-model comparison, with and without per-dataset centering | 3.1, 3.2 |
| `09_tuning.R` | Nested cross-validation tuning | 3.1, Table S1 |
| `15_corrected_ci.R` | Corrected resampled *t*-test confidence intervals | 3.1 |
| `02_leakage_audit.R` | Leakage audit: batch correction, cancer samples in training | 3.2 |
| `02b_leak_decomposition.R` | Feature selection inside vs outside cross-validation | 3.2 |
| `02c_mechanism_tests.R` | ComBat covariate variants (true, shuffled, random ages, cancer status) | 3.2, Table 3 |
| `05_final_shap.R` | SHAP importance, interactions and fold stability | 3.3 |
| `04_genomic_context.R` | Chromosome and gene context of recurring pairs | 3.3 |
| `03_interaction_ablation.R` | Ablation of top-pair CpGs | 3.4 |
| `05b_controls.R` | Additive null and importance-matched controls | 3.4, Table 4 |
| `10c_positive_control_v2.R` | Positive control, single run per setting | 2.5 |
| `14_positive_control_repeated.R` | Positive control repeated over 20 planted sets | 3.5, Table 5, Fig. 5 |
| `14b_shuffled_term_control.R` | Shuffled planted term control | 3.5 |
| `07a_rebuild_external.R` | Builds blood and tumour matrices (run before 07 and 07b) | 2.1 |
| `07b_blood_tumour_models.R` | Age prediction in blood and tumours | 3.6 |
| `07_blood_tumour_interactions.R` | Interaction-pattern similarity across tissues | 3.6, Table S3 |
| `08_pathway_enrichment.R` | Gene Ontology enrichment | 3.7 |
| `12_thesis_figures.R` | Figures from saved results | Figs. 2–6 |

`10_positive_control.R` and `10b_oracle_checks.R` are the first version of the positive control and the checks showing why it was replaced (the planted effect was concentrated in a few samples and was not learnable); they are kept for transparency.

Random seeds are set in the scripts. Run times range from seconds (`15_corrected_ci.R`) to about an hour (`14_positive_control_repeated.R`) on a laptop.

## License

MIT (see `LICENSE`).
