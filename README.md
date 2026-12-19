# Eight decades of follow-up link life-course exposures to proteomic organ ageing and longevity

This repository contains the analysis code supporting the manuscript *Eight decades of follow-up link life-course exposures to proteomic organ ageing and longevity*. The National Survey of Health and Development (NSHD) analyses characterise variation in proteomic organ ageing and its prognostic associations with longevity (Aim 1), describe differences in organ ageing across life-course histories (Aim 2), and examine proteome-wide correlates of life-course exposures and longevity (Aim 3). The repository also includes code for the corresponding UK Biobank analyses.

## Data access

The study data are held under controlled access. Bona fide researchers can apply for NSHD data through the [NSHD data access procedure](https://skylark.ucl.ac.uk/NSHD/access/). External access to the linked clinical and mortality data is restricted under the study’s agreements with NHS Digital. Researchers can apply separately for access to [UK Biobank data](https://www.ukbiobank.ac.uk/). Run the scripts in an environment authorised for the relevant data.

## Software requirements

### R

The R analyses used R 4.4.1 (2024-06-14 ucrt). The table lists the package versions recorded for the study. Preparing the proteomic data also requires a version of [SomaDataIO](https://somalogic.github.io/SomaDataIO/) that supports `read_adat()` and `lift_adat()`.

| Package | Version |
| --- | --- |
| broom | 1.0.6 |
| car | 3.1.2 |
| caret | 7.0.1 |
| dplyr | 1.1.4 |
| ggplot2 | 4.0.1 |
| ggridges | 0.5.6 |
| ggsci | 3.0.2 |
| glmnet | 4.1.8 |
| haven | 2.5.4 |
| lmerTest | 3.1.3 |
| mfp | 1.5.5.1 |
| mice | 3.16.0 |
| miceadds | 3.17.44 |
| mitml | 0.4.5 |
| openxlsx | 4.2.8 |
| purrr | 1.0.2 |
| QRISK3 | 0.6.0 |
| readxl | 1.4.3 |
| sandwich | 3.1.0 |
| scales | 1.4.0 |
| stringr | 1.5.1 |
| survival | 3.7.0 |
| tibble | 3.2.1 |
| tidyr | 1.3.0 |
| tidyverse | 2.0.0 |

### Python

The study environment recorded Python 3.8. For a fresh installation, the [OrganAge package documentation](https://github.com/hamiltonoh/organage#system-requirements) specifies Python 3.9–3.10 and scikit-learn 1.0.2 for the trained models. Run the following command in a terminal with the appropriate environment activated.

```bash
python -m pip install organage "scikit-learn==1.0.2"
```

The organ-age workflow applies the published OrganAge models. It is provided as [plain-text Python code](2_Generate_organ_ages_rev.txt). Save a local copy as `2_Generate_organ_ages_rev.py` and run `python 2_Generate_organ_ages_rev.py` from the terminal.

## NSHD workflow

Run each script from the directory containing its inputs, or set the input directory for that step as shown below. Make the required outputs from earlier steps available in the input directory for each subsequent step.

| Step | Script | Inputs and outputs |
| --- | --- | --- |
| 1. Prepare proteomic data | [1_Loading_and_cleaning_proteomic_data.R](1_Loading_and_cleaning_proteomic_data.R) | Reads `proteomics.adat`, `sample_key.xlsx`, `agen09.csv` and `mortality.csv`. Writes `prot_final.csv` and `meta_final.csv`. Maintain any sample-linkage corrections in the local sample key. |
| 2. Estimate organ ages | [2_Generate_organ_ages_rev.txt](2_Generate_organ_ages_rev.txt) | Reads `prot_final.csv` and `meta_final.csv` and writes `organages.csv`. Step 1 bridges the SomaScan v5.0 measurements to the v4.1 signal scale used in this step. |
| 3. Assemble the analytical dataset | [3_Load_variables_and_clean_data_rev.R](3_Load_variables_and_clean_data_rev.R) | Combines `organages.csv` with `life_course_1.csv` through `life_course_8.csv` in their original extract order, plus `adversity_data.csv`, `mortality.csv`, `hospital_inpatient.csv` and `hospital_outpatient.csv`. Writes `dataset_inc.RData`. |
| 4. Impute life-course and covariate data | [4_Multiple_imputation_rev.R](4_Multiple_imputation_rev.R) | Reads `dataset_inc.RData` and writes `imp_data.RData` with 30 imputations, together with diagnostic plots and a summary. Derived exposures are recalculated from their components during imputation. |
| 5. Analyse organ-age variation and prognosis | [5_Aim_1_Generate_Results.R](5_Aim_1_Generate_Results.R) | Uses `dataset_inc.RData` and `imp_data.RData`. Produces results for organ-age variation (Aim 1A), prognostic associations (Aim 1B) and supporting incident-disease analyses. Writes `Aim_1_results.xlsx` and figures. Incident-disease cumulative incidence is estimated using Aalen–Johansen with death as a competing event. |
| 6. Analyse life-course histories and organ ageing | [6_Aim_2_Generate_Results.R](6_Aim_2_Generate_Results.R) | Uses `dataset_inc.RData`, `imp_data.RData` and the additional inputs described below. Writes `Aim_2_results.xlsx` and figures. |
| 7. Analyse proteome-wide associations | [7_Aim_3_Generate_Results.R](7_Aim_3_Generate_Results.R) | Uses `dataset_inc.RData`, `imp_data.RData`, `prot_final.csv` and the assay annotation workbook. Writes `Proteome_wide_results.xlsx`. The endpoint-specific scripts below produce the revised MED9 and SELENOP mortality estimates. |

Aim 2 also reads `imp_data_men.RData` and `imp_data_women.RData` for the sex-interaction analyses. These hold the objects `imputed_data_men` and `imputed_data_women` from imputations performed separately by sex. The participation comparison uses the prepared cohort-wide `dataset_all.csv`. The protein-level follow-up uses `proteomics_final.csv`, `organ_clock_coef.xlsx`, `Somamer_seqids_match.xlsx` and the assay annotation workbook. Both Aim 2 and Aim 3 read the annotation workbook as `3.6 SL00000906_SomaScan_11K_v5.0_Plasma_Serum_Annotated_Menu.xlsx`.

| Step | Input directory setting | Output directory setting |
| --- | --- | --- |
| Proteomic preparation | `PROTEOMICS_INPUT_DIR` | `PROTEOMICS_OUTPUT_DIR` |
| Organ-age estimation | `ORGANAGE_INPUT_DIR` | `ORGANAGE_OUTPUT_DIR` |
| NSHD data preparation | `NSHD_INPUT_DIR` | `NSHD_OUTPUT_DIR` |
| General imputation | `MI_INPUT_DIR` | `MI_OUTPUT_DIR` |
| Aim 1 | `AIM1_INPUT_DIR` | `AIM1_OUTPUT_DIR` |
| Aim 2 | `AIM2_INPUT_DIR` | `AIM2_OUTPUT_DIR` |
| Aim 3 | `PROTEOME_INPUT_DIR` | `PROTEOME_OUTPUT_DIR` |

If the Aim 1 survival inputs are stored separately, use `AIM1_SURVIVAL_INPUT_DIR` to specify the directory containing the survival analysis copies of `dataset_inc.RData` and `imp_data.RData`.

### Complete-case and inverse-probability-weighted analyses

- [Complete_cases.R](Complete_cases.R) reads `dataset_inc.RData` and derives the life-course exposures from observed components. It writes estimates, 95% confidence intervals and model-specific sample sizes for the 64 Aim 2 exposure–clock comparisons to `CC.xlsx`. The directory settings are `CC_INPUT_DIR` and `CC_OUTPUT_DIR`.
- [Multiple_imputation_IPW_included.R](Multiple_imputation_IPW_included.R) reads the prepared cohort-wide `dataset_all.RData` and produces `imp_data_included.RData`. [Multiple_imputation_IPW_not_included.R](Multiple_imputation_IPW_not_included.R) reads the cohort-wide dataset and the eligibility roster `int63_response.dta` and produces `imp_data_not_included.RData`. The scripts impute the two groups separately and save imputation diagnostics. The cohort-wide dataset and roster are controlled inputs prepared separately from `dataset_inc.RData`.
- [IPW.R](IPW.R) pairs the completed datasets, estimates inclusion probabilities among eligible cohort members and calculates stabilised inverse-probability weights for the proteomic sample. It writes weighted and unweighted Aim 2 estimates, covariate balance, weight distributions and effective sample sizes to `IPW.xlsx`, and the overlap plot to `IPW_overlap.pdf`. The two imputation scripts and `IPW.R` use `IPW_INPUT_DIR` and `IPW_OUTPUT_DIR`.

### Endpoint-specific imputation and survival analyses

For the adjusted incident-disease analyses, the scripts exclude prevalent cases and include the event type and separate Nelson–Aalen cumulative hazard estimates for diagnosis and competing death in the imputation model. Estimates from the cause-specific Cox models are then pooled across imputations. The MED9 and SELENOP scripts include the death indicator and Nelson–Aalen cumulative hazard for all-cause mortality in their imputation models.

| Script | Analysis and outputs |
| --- | --- |
| [end-point-specific-imp-ckd.R](end-point-specific-imp-ckd.R) | CKD analysis with adjustment for eGFR and HbA1c. Writes `mi_ckd.rds` and `ckd_egfr.csv`. |
| [end-point-specific-imp-copd.R](end-point-specific-imp-copd.R) | COPD analysis with adjustment for smoking pack-years. Writes `mi_copd.rds` and `copd_smok.csv`. |
| [end-point-specific-imp-ihd.R](end-point-specific-imp-ihd.R) | IHD analysis with adjustment for QRISK3, calculated separately in each completed dataset. Writes `mi_ihd.rds` and `ihd_qrisk.csv`. |
| [end-point-specific-imp-med9.R](end-point-specific-imp-med9.R) | MED9 and all-cause mortality, including the smoking comparison. Writes `mi_med9.rds`, `med9_surv.csv` and `med9_smoking_comparison.csv`. |
| [end-point-specific-imp-selenop.R](end-point-specific-imp-selenop.R) | SELENOP and all-cause mortality, including the smoking comparison. Writes `mi_selenop.rds`, `selenop_surv.csv` and `selenop_smoking_comparison.csv`. |

Each script reads `dataset_inc.RData`. The MED9 and SELENOP scripts also read `prot_final.csv`. The directory settings use the corresponding prefix (`CKD`, `COPD`, `IHD`, `MED9` or `SELENOP`) followed by `_INPUT_DIR` or `_OUTPUT_DIR`.

## UK Biobank analyses

1. [8_UKB_load_and_clean_data.R](8_UKB_load_and_clean_data.R) combines precomputed organ-age gaps (`norm_age_gaps_instance_0.csv`) with the authorised baseline age, sex, alcohol, self-rated health and education extracts and the Olink brain-protein extract. Set the working directory and Olink input path in the script for the local environment. The script writes `dataset.RData`.
2. [9_UKB_analysis.R](9_UKB_analysis.R) reads `dataset.RData` and the Olink brain-protein extract, named `olink_brain_age_proteins.csv` for this step. It writes `UKB_results.xlsx` with the analyses of alcohol intake and brain ageing, brain proteins, and education and Conventional ageing. The directory settings are `UKB_INPUT_DIR` and `UKB_OUTPUT_DIR`.

The UK Biobank survival analyses reported in the manuscript were run in Python using `lifelines`. The two R scripts above cover UK Biobank data preparation and the life-course exposure and organ-age comparisons.
