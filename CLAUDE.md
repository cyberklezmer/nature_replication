# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Project Overview

R-based research project comparing Czech scientific reproducibility survey data (N=1,021 respondents from 4 Czech institutions, 2019) with Baker's 2016 Nature reproducibility crisis survey (N=1,576). Documentation and variable names are in Czech.

## Running the Pipeline

The pipeline has four stages, run in order:

**1. Preprocess raw data** (run once when source Excel files change):
```r
rmarkdown::render("R_work/preprocess.Rmd")
# Produces: dataAll.RData (N=1,021, 161 variables)
```

**2. Generate main reports** (knit in RStudio or via `rmarkdown::render`):
```r
rmarkdown::render("R_work/replication.Rmd")  # Baker vs Czech comparison
rmarkdown::render("R_work/sample.Rmd")       # Czech-only descriptives
```

Both reports share `R_work/common.R` (sourced automatically) for data loading, field weighting, and comparison functions.

**3. PCA and regression** (run from `data_and_R_src/`):
```r
source("data_and_R_src/PCA_analysis.R")      # Polychoric PCA on 7 item groups
source("data_and_R_src/regression_CORE.R")   # Multinomial logistic regression with MI
```

**4. Summary tables**:
```r
source("data_and_R_src/report_numbers.R")
```

### Sensitivity analysis parameters

`replication.Rmd` and `sample.Rmd` have YAML params for sensitivity runs:
- `time_cutoff_min`: exclude fast respondents (0 = none, try 10/12/15)
- `basic_only`: keep only basic researchers (Q3)
- `drop_math`: exclude mathematicians (no Baker counterpart; default TRUE)

## Architecture

```
Raw data (Excel, 4 institutions + Baker reference)
    └─→ R_work/preprocess.Rmd → dataAll.RData
            └─→ R_work/common.R (harmonize Czech↔Baker, field reweighting, helpers)
                    ├─→ R_work/replication.Rmd → reports/replication.html
                    └─→ R_work/sample.Rmd     → reports/sample.html

dataAll.RData
    └─→ data_and_R_src/PCA_analysis.R (polychoric PCA, 7 groups, varimax+oblimin)
            └─→ data_and_R_src/regression_CORE.R (GLM + multiple imputation, 20 datasets)
                    └─→ regression_CORE/*.csv (block_models, item_models, joint_models)
```

**Key files:**
- `R_work/common.R` — shared setup sourced by both reports; edit here to affect all comparisons
- `R_work/preprocess.Rmd` — variable renaming (Q-numbers → short names), recoding, merging institutions
- `data_and_R_src/PCA_analysis.R` — defines `runPCA()` function called by regression script
- `data_and_R_src/functions.R` — helper functions (variable importance, confusion matrix viz)
- `R_work/readme.md` — full pipeline documentation, open decisions, parameter descriptions

**Output directories:** `reports/` (HTML), `regression_CORE/` (CSV model results), `report_numbers/` (tables), `figures/` (PCA plots)

## Key Variables

| Short name | Survey Q | Meaning |
|---|---|---|
| `krize_rep` | Q6/Q16 | Opinion on crisis (significant/slight/none) — primary outcome |
| `rep_podil` | Q7 | % reproducible work in field |
| `nerep_jaMuj/jaCizi/oniMuj` | Q18–Q20 | Reproduction failure experience (yes/no) |
| `fakt_*` (14 vars) | Q8/Q16 | Factors contributing to irreproducibility |
| `spec_hlavni` | — | Field (Chemistry/Physics/Biology/Medicine/Astronomy/Earth/Other) |
| `gender`, `vek`, `kar_*` | — | Demographics and career variables |

## Design Decisions

- **Field weighting**: Czech respondents are reweighted to Baker's field distribution in `common.R` before cross-survey comparisons
- **Polychoric PCA**: Used in `PCA_analysis.R` because survey items are ordinal
- **Multiple imputation**: `regression_CORE.R` uses `mice` (20 datasets by default) to handle missing data
- **Oblimin rotation**: Allows PCA components to correlate; varimax also computed for comparison
- Czech institutions: AV ČR (`objektivitaAV.xls`), Charles U (`UK`), Masaryk U (`MU`), South Bohemia U (`JU`)
