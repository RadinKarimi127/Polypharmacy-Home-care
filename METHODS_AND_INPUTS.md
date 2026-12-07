# Methods and input specification

## Cohort and exposure

- Adults aged 65 years or older at the first qualifying home-care record between 1 January 2015 and 31 March 2023, with at least 365 days of usable registration history. The eligibility flag must incorporate the study-specific linkage, registration and prior care-setting exclusions. Home-care recipients are identified using the study-specific home-care clinical codelist.
- Baseline medication burden is the number of eligible BNF level 3 groups (the first six characters of `BNFChapter`) with at least two distinct prescription issues in the 180 days before index, including at least one in the preceding 90 days. Index-day issues are excluded. Different strengths within the same BNF group are counted once. Group counts are not counts of individual active substances. The approved product exclusion mapping is supplied separately.
- Polypharmacy is defined as at least five qualifying groups; alternative thresholds are 6, 7, 8, 10 and 15, each compared with its corresponding lower-count group.
- The electronic Frailty Index (eFI) excludes the polypharmacy deficit: number of 35 non-polypharmacy deficits present divided by 35. Fit ≤0.12; mild >0.12–0.24; moderate >0.24–0.36; severe >0.36.
- Charlson Comorbidity Index (CCI): primary care diagnoses during the 12 months before index, using CPRD medcodes and SNOMED CT concepts based on the primary-care adaptation of Khan et al. (2010; doi:10.1186/1471-2296-11-1). Scores are grouped as 0, 1, 2 and ≥3. The scoring helper requires validated condition flags, hierarchy rules applied upstream, and named weights from the study definition.

## Outcomes and follow-up

Acute hospitalisation, falls/fall-related injury, constipation, urinary incontinence and death. ADE is the first of the three nonfatal clinical events; ADE components are identified using the study-specific clinical codelists. Hospital admissions and other events are classified upstream from the approved linked records. Four composites use the first of hospitalisation/death, hospitalisation/ADE, ADE/death and any of these events. The code uses a maximum of 730 days, censors at the earliest applicable administrative end, and treats death as a competing event for nonfatal outcomes. Nonfatal events on the index date and zero-duration Cox observations are excluded; nonfatal event/death date ties favour the event.

## Statistical models

Cox models adjust for frailty, CCI, prior admission, GP contacts and rurality, with strata for age band, gender, deprivation quintile, region and index calendar year. A COVID indicator defined entirely by calendar year adds no information within index-year strata. Efron ties are used. Models use complete cases for required variables and exclude unclassified gender; categorical missingness may be encoded explicitly in the input where justified.

The propensity score model is logistic regression using the same baseline variables, with calendar year as a factor. Stabilised ATE weights are truncated at the 1st and 99th percentiles. Balance is assessed using maximum absolute standardised mean differences across category levels with the unweighted pooled SD as denominator. Weighted logistic regression estimates 90-day recorded-event odds ratios using HC0 robust standard errors. Individuals without recorded events contribute zero; incomplete administrative follow-up is reported separately. These are recorded-event probabilities, not censoring-adjusted fixed-horizon cumulative incidence.

Mortality landmarks restrict to people alive and observed beyond day 30 or 90 and retain baseline exposure. The time-updated Cox model uses validated first qualifying assessment dates, with baseline exposed participants exposed from entry and later exposed participants switching once at qualification. First qualifying assessment dates are supplied as inputs.

## Input files

All files are CSV, identifiers are character strings and dates use `YYYY-MM-DD`. Prepare these tables from authorised study extracts; the schema is a portable interface rather than the native CPRD schema.

| File | Required columns |
|---|---|
| `patients.csv` | `patid`, `birth_date`, `registration_start`, `practice_uts` (start of usable practice history), `registration_end`, `practice_end`, `carehome_date` (qualifying exit), `death_date`, `eligible` (0/1) |
| `homecare.csv` | `patid`, `event_date` (approved codelist matches); alternatively supply `observations.csv` (`patid`, `event_date`, `medcodeid`) and `homecare_codelist.csv` (`medcodeid`) |
| `prescriptions.csv` | `patid`, `issue_id`, `prodcodeid`, `issue_date` |
| `products.csv` | `prodcodeid`, `BNFChapter`, `include` (0/1, approved eligibility/exclusions) |
| `covariates.csv` | `patid`, `gender` (Male/Female), `ageband`, `frailty_category`, `cci_category`, `prior_hospital_admission` (0/1), `gp_contacts`, `imd_quintile`, `rural_urban`, `region` |
| `events.csv` | `patid`, `event_date`, `event_type` (hosp, fall, constipation, incontinence) |
| `assessments.csv` (optional) | `patid`, `first_poly_date` (one row per cohort member; missing only if never exposed during observed follow-up) |

The eFI and CCI scoring functions accept separate patient-level flag tables with one row per patient and binary columns for the validated deficits or conditions. Use the resulting categories to prepare `covariates.csv`. Clinical-code mapping and hierarchy resolution are performed when preparing the input tables. The approved birth-date/age derivation, complete eligibility flags, HES admission filters, ADE phenotypes, medication inclusion flags and longitudinal assessment dates are upstream inputs.

## Repository scope

The scripts use standardised study inputs and cover the principal cohort and regression analyses. Raw-extract processing, full clinical phenotype mapping, absolute-risk estimation, Fine–Gray models, COVID exclusion and interaction analyses are outside the scope of this repository. The analysis script exports cohort counts, event counts, model estimates and weighting diagnostics. Reference cohort counts are 82,919 participants overall and 36,939 with baseline polypharmacy. Keep patient-level inputs and outputs within the authorised research environment.
