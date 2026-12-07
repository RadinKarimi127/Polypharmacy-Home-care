# Polypharmacy and adverse health outcomes among older home care recipients in England

R code accompanying the retrospective cohort study using linked Clinical Practice Research Datalink (CPRD) Aurum and Hospital Episode Statistics (HES) data, 2015–2023.

## Overview

This study examines the associations between polypharmacy and hospitalisation, adverse drug events (ADEs) and all-cause mortality among older adults receiving home care in England. The repository provides a curated implementation of the principal analytical procedures described in the manuscript, reconstructed from the study materials.

The scripts cover cohort construction, baseline polypharmacy, frailty and comorbidity scoring, outcome definitions, Cox regression, inverse probability of treatment weighting (IPTW), mortality analyses and sensitivity analyses.

## Repository structure

| File | Description |
| --- | --- |
| `01_data_preparation.R` | Cohort construction, exposure, covariates and outcomes |
| `02_models.R` | Statistical models and sensitivity analyses |
| `03_figures.R` | Forest plots |
| `run_analysis.R` | Main analysis script |
| `check_definitions.R` | Checks of analytical definitions |
| `METHODS_AND_INPUTS.md` | Input requirements and analytical specifications |

## Running the analysis

The study used R version 4.5.0. Required packages:

```r
install.packages(c("data.table", "survival", "sandwich", "ggplot2"))
```

Prepare the study-specific input tables and clinical codelists as described in [METHODS_AND_INPUTS.md](METHODS_AND_INPUTS.md). From the repository root, specify the input and output directories and run:

```r
Sys.setenv(CPRD_INPUT_DIR = "/path/to/inputs",
           CPRD_OUTPUT_DIR = "/path/to/outputs")
source("run_analysis.R")
```

## Data availability

Patient-level data are not included in this repository. Access to CPRD and linked datasets is subject to the relevant approvals and data licensing arrangements. Further information is available at [cprd.com](https://www.cprd.com/).
