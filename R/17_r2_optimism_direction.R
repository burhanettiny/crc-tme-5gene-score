## ============================================================
## 17_r2_optimism_direction.R                (second revision, R2)
## Runs from data/processed only. Run from the repository root.
##  A. Optimism-corrected performance of the whole LASSO-Cox procedure
##     in TCGA-COAD (Harrell bootstrap, B = 200: gene selection, lambda
##     and coefficients re-estimated in every bootstrap sample)
##     -> C-index, 3-year AUC, HR per SD, bootstrap calibration slope
##  B. Direction concordance of the five component genes between
##     TCGA-COAD and GSE39582 (univariable, multivariable, + stage)
## Outputs: results/revision2/R2_Table17A_*.csv, R2_Table17B_*.csv
## ============================================================
source("R/00_helpers.R")
dir.create("results/revision2", recursive = TRUE, showWarnings = FALSE)
out2 <- function(f) file.path("results/revision2", f)
sink(out2("17_log.txt"), split = TRUE)

## ---------------- A. Optimism correction (Harrell bootstrap) ----------------
perf <- function(lp, time, ev, t3 = 1095) {
  if (all(lp == lp[1])) return(c(C = 0.5, AUC3 = 0.5, logHR = 0))
  C <- concordance(Surv(time, ev) ~ lp, reverse = TRUE)$concordance
  a <- timeROC(T = time, delta = ev, marker = lp, cause = 1, times = t3, iid = FALSE)$AUC[2]
  c(C = C, AUC3 = unname(a), logHR = unname(coef(coxph(Surv(time, ev) ~ scale(lp))))) }
tt <- tc$OS.time; ee <- tc$OS
app <- perf(as.numeric(X10 %*% b_orig), tt, ee)
B <- 200; set.seed(2026)
res <- t(sapply(seq_len(B), function(b) {
  i <- sample.int(nrow(X10), replace = TRUE)
  set.seed(b); cv <- suppressWarnings(cvg(X10[i, ], Surv(tt[i], ee[i])))
  bb <- as.numeric(coef(cv, s = "lambda.min"))
  lp_boot <- as.numeric(X10[i, ] %*% bb); lp_orig <- as.numeric(X10 %*% bb)
  slope <- if (any(bb != 0)) unname(coef(coxph(Surv(tt, ee) ~ lp_orig))) else NA
  c(perf(lp_boot, tt[i], ee[i]) - perf(lp_orig, tt, ee), slope = slope, n_genes = sum(bb != 0)) }))
opt <- colMeans(res[, c("C","AUC3","logHR")])
OPT <- data.frame(metric = c("Harrell's C-index", "3-year time-dependent AUC", "HR per SD"),
  apparent = round(c(app[1:2], exp(app[3])), 3),
  optimism = round(c(opt[1:2], NA), 3),
  corrected = round(c(app[1:2] - opt[1:2], exp(app[3] - opt[3])), 3),
  GSE39582_external = c(NA, NA, NA))
## external reference values for the same metrics in GSE39582
gG <- perf(gs$risk_score, gs$os_time, gs$os_event, t3 = 36)        # GSE39582 follow-up in months
OPT$GSE39582_external <- round(c(gG[1:2], exp(gG[3])), 3)
print(OPT, row.names = FALSE)
cat(sprintf("\nBootstrap calibration slope (shrinkage): mean %.2f (2.5–97.5%%: %.2f–%.2f); null models in %d / %d bootstrap samples; median genes selected %d\n",
            mean(res[, "slope"], na.rm = TRUE), quantile(res[, "slope"], 0.025, na.rm = TRUE), quantile(res[, "slope"], 0.975, na.rm = TRUE),
            sum(res[, "n_genes"] == 0), B, as.integer(median(res[, "n_genes"]))))
write.csv(OPT, out2("R2_Table17A_optimism_corrected.csv"), row.names = FALSE)
write.csv(data.frame(metric = c("bootstrap calibration slope, mean", "2.5%", "97.5%", "null models", "B"),
                     value = c(round(mean(res[, "slope"], na.rm = TRUE), 3),
                               round(quantile(res[, "slope"], c(.025, .975), na.rm = TRUE), 3),
                               sum(res[, "n_genes"] == 0), B)),
          out2("R2_Table17A_bootstrap_slope.csv"), row.names = FALSE)

## ---------------- B. Direction concordance of the five genes ----------------
hr_tab <- function(Z, time, ev, stage, cohort) {
  Z <- as.data.frame(zs(Z))
  uni <- t(sapply(G5, function(g) summary(coxph(Surv(time, ev) ~ Z[[g]]))$conf.int[1, c(1, 3, 4)]))
  puni <- sapply(G5, function(g) summary(coxph(Surv(time, ev) ~ Z[[g]]))$coefficients[1, 5])
  mv <- summary(coxph(Surv(time, ev) ~ ., data = Z[, G5]))
  mvs <- summary(coxph(Surv(time, ev) ~ ., data = cbind(Z[, G5], stage = factor(stage, levels = c("I-II","III-IV")))))
  f <- function(m, g) sprintf("%.2f (%.2f–%.2f)", m$conf.int[g, 1], m$conf.int[g, 3], m$conf.int[g, 4])
  data.frame(cohort = cohort, gene = G5,
    univariable = sprintf("%.2f (%.2f–%.2f)", uni[, 1], uni[, 2], uni[, 3]), p_uni = signif(puni, 3),
    multivariable = sapply(G5, f, m = mv), p_multi = signif(mv$coefficients[G5, 5], 3),
    multivariable_stage = sapply(G5, f, m = mvs), p_multi_stage = signif(mvs$coefficients[G5, 5], 3),
    sign_multi = ifelse(mv$coefficients[G5, 1] > 0, "+", "−"), LASSO_TCGA_sign = ifelse(b_orig[G5] > 0, "+", "−")) }
DIR <- rbind(hr_tab(X10[, G5], tc$OS.time, tc$OS, tc$stage_binary, "TCGA-COAD"),
             hr_tab(G10[, G5], gs$os_time, gs$os_event, gs$stage_binary, "GSE39582"))
print(DIR, row.names = FALSE)
cat("\nSign agreement of multivariable coefficients, TCGA vs GSE39582:",
    sum(DIR$sign_multi[DIR$cohort == "TCGA-COAD"] == DIR$sign_multi[DIR$cohort == "GSE39582"]), "/ 5\n")
## score rebuilt with GSE39582-refitted (unpenalized) weights vs TCGA weights
bG <- coef(coxph(Surv(gs$os_time, gs$os_event) ~ ., data = as.data.frame(zs(G10[, G5]))))
cat("Correlation of TCGA LASSO weights (z-scale) with GSE39582 refitted weights: r =",
    round(cor(b_orig[G5] * apply(X10[, G5], 2, sd), bG), 2), "\n")
write.csv(DIR, out2("R2_Table17B_gene_direction.csv"), row.names = FALSE)
sink()
cat("\nDone. Outputs in results/revision2/\n")
