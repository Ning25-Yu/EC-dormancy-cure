# Immune dormancy, demographic noise and cure in endometrial cancer

R code and data for the paper "Immune Dormancy, Demographic Noise and Cure in Endometrial
Cancer: A Size-Structured Model" by X. Liu, N. Yu, X. He, K. Yang and Y. Yang (submitted to
*Bioengineering*).

The scripts fit a reduced mechanistic cure model to progression-free intervals in TCGA-UCEC,
check it in CPTAC-3, and run the numerical experiments on the second-order size-structured
model.

## Folders

| Folder | Content |
|---|---|
| `code/` | R scripts, numbered in the order in which they are run |
| `data/raw/` | analysis tables built from public TCGA-UCEC and CPTAC-3 data |
| `data/derived/` | model-ready tables written by `01_prepare_data.R` |
| `results/` | tables (`.csv`) and fitted models (`.rds`) |
| `figures/` | figures (PDF and PNG), with multi-panel figures also saved panel by panel |

The folder names are set in `code/paths.R`.

## Scripts

| Script | Content |
|---|---|
| `00_functions.R` | constants, the reduced model, comparison models and plotting functions |
| `01_prepare_data.R` | analysis tables for TCGA-UCEC and CPTAC-3 |
| `02_base_model_and_roles.R` | base model, covariate roles and backward elimination |
| `03_prediction_benchmark.R` | comparison with Cox regression, a mixture cure model, a random survival forest and a Kaplan-Meier baseline |
| `04_clinical_outputs.R` | cure probability, conditional cure, time to cure and relapse timing (200 bootstrap replicates) |
| `05_simulation_verification.R` | checks of the closed-form results by ODE integration and simulation |
| `06_role_assignment_simulation.R` | simulated cohorts for the role analysis |
| `07_theta_profile.R` | profile likelihood over the immune level |
| `08_bioinformatics_context.R` | immune and proliferative context of the risk score |
| `09_first_order_model.R` | model without size diffusion |
| `10_second_order_model.R` | experiments on the second-order model |
| `11_figures_statistics.R` | figures of the statistical analysis |
| `12_figures_mathematics.R` | figures of the mathematical model |

## Running

```bash
bash run_all.sh          # all steps
bash run_all.sh 03 11    # steps whose names start with 03 or 11
```

Each step writes its log to `results/log_<step>.txt`, and the run stops at the first step that
fails. Steps 04, 06 and 10 take the longest. A single script can also be run on its own, for
example `Rscript code/03_prediction_benchmark.R`.

The construction of the four-gene signature (differential expression, LASSO and stepwise Cox
regression) is not included. The scripts start from the risk score, which is a column of
`data/raw/tcga_analysis.csv`.

## Requirements

R 4.3 or later with `data.table`, `survival`, `numDeriv`, `timeROC`, `ranger`, `Matrix`,
`deSolve`, `ggplot2`, `patchwork`, `scales` and `viridisLite`. The results in the paper were
obtained with R 4.3.3, data.table 1.14.10, survival 3.5-8, numDeriv 2016.8-1.1, ranger 0.16.0,
timeROC 0.4.1, Matrix 1.6-5, deSolve 1.40, ggplot2 4.0.4 and patchwork 1.3.2.

The role-analysis simulation (`06_role_assignment_simulation.R`) uses 40 replicates per
scenario and the seed 2026 by default. Both can be changed on the command line, for example
`Rscript 06_role_assignment_simulation.R 100 1`.

## Data

`data/raw/` contains de-identified tables derived from the public TCGA-UCEC and CPTAC-3 cohorts
(Genomic Data Commons and cBioPortal): follow-up, stage, grade, histology, expression of the
genes used here and the risk score.
