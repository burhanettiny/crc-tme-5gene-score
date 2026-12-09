## run_revision2.R — second revision (R2) analyses. Run from the repository root.
## 1) one-time package installation (skip lines already installed)
# install.packages(c("rms", "riskRegression", "tidyestimate"))
# BiocManager::install(c("TCGAbiolinks", "hgu133plus2.db"))

source("R/14_r2_auc_calibration_myc_rule.R")   # processed data only, ~10 min
source("R/15_r2_xcell_purity_null.R")          # GSE39582 series matrix + TCGA Xena download
## R/16 needs results/cohort1_expr.rds and cohort2_expr.rds:
# source("R/01_cohort1_DEG_PPI.R"); source("R/02_cohort2_DEG_PPI.R")
# source("R/16_r2_discovery_robustness.R")     # ~20-30 min
