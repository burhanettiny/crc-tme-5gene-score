## ============================================================
## 14_r2_auc_calibration_myc_rule.R          (second revision, R2)
## Runs from data/processed only (no downloads). Run from the repo root.
##  A. Time-dependent AUC at 1, 3 and 5 years with 95% CI
##     (score, stage, stage + score) in TCGA-COAD and GSE39582
##  B. Calibration: calibration slope of the TCGA score in GSE39582;
##     bootstrap-corrected calibration curves and Brier scores
##  C. MYC: correlation with the 5 genes and xCell compartments,
##     univariable Cox, LASSO with MYC forced into the model
##  D. Pre-specified, annotation-based hub-gene rule (GO terms)
##     -> LASSO-Cox in TCGA -> validation in GSE39582
## Outputs: results/revision2/R2_*.csv / .png
## ============================================================
source("R/00_helpers.R")
suppressPackageStartupMessages({
  library(rms); library(riskRegression); library(ggplot2)
  library(AnnotationDbi); library(org.Hs.eg.db)
})
dir.create("results/revision2", recursive = TRUE, showWarnings = FALSE)
out2 <- function(f) file.path("results/revision2", f)
sink(out2("14_log.txt"), split = TRUE)

tc$time_m <- tc$OS.time / 30.4375                       # TCGA follow-up in months
tc$risk_z <- as.numeric(scale(tc$risk_score)); gs$risk_z <- as.numeric(scale(gs$risk_score))

## ---------------- A. Time-dependent AUC (1, 3, 5 years) ----------------
auc_tab <- function(d, cohort) {
  m0 <- coxph(Surv(time_m, event) ~ stage_f, data = d)
  m1 <- coxph(Surv(time_m, event) ~ stage_f + risk_z, data = d)
  mk <- list(`5-gene score` = d$risk_z, `Stage` = predict(m0, type = "lp"),
             `Stage + 5-gene score` = predict(m1, type = "lp"))
  do.call(rbind, lapply(names(mk), function(n) {
    r  <- timeROC(T = d$time_m, delta = d$event, marker = mk[[n]], cause = 1, times = c(12, 36, 60), iid = TRUE)
    ci <- confint(r)$CI_AUC / 100
    data.frame(cohort = cohort, marker = n, horizon_years = c(1, 3, 5),
               AUC = round(unname(r$AUC), 3), L95 = round(ci[, 1], 3), U95 = round(ci[, 2], 3)) })) }
dT <- data.frame(time_m = tc$time_m, event = tc$OS, stage_f = tc$stage_f, risk_z = tc$risk_z)
dG <- data.frame(time_m = gs$os_time, event = gs$os_event, stage_f = gs$stage_f, risk_z = gs$risk_z)
dG <- dG[dG$time_m > 0, ]
AUC <- rbind(auc_tab(dT, "TCGA-COAD (training, apparent)"), auc_tab(dG, "GSE39582 (validation)"))
print(AUC, row.names = FALSE)
write.csv(AUC, out2("R2_TableA_timeAUC_1_3_5y.csv"), row.names = FALSE)

## ---------------- B. Calibration ----------------
## B1. Calibration slope of the TCGA-derived score in GSE39582.
##     Ideal = 1 when the per-SD log-hazard is transported unchanged.
bT <- coef(coxph(Surv(time_m, event) ~ risk_z, data = dT))
bG <- coef(coxph(Surv(time_m, event) ~ risk_z, data = dG))
fitS <- coxph(Surv(time_m, event) ~ I(risk_z * bT), data = dG)
slope <- data.frame(beta_TCGA_perSD = bT, beta_GSE_perSD = bG,
                    calibration_slope = unname(coef(fitS)),
                    L95 = unname(confint(fitS)[1]), U95 = unname(confint(fitS)[2]))
cat("\nCalibration slope of the TCGA score in GSE39582:\n"); print(round(slope, 3))
write.csv(round(slope, 3), out2("R2_TableB1_calibration_slope.csv"), row.names = FALSE)

## B2. Bootstrap-corrected calibration (rms::calibrate, B = 300) of
##     stage + score models, 3 and 5 years, in each cohort.
cal_plot <- function(d, cohort) {
  assign("dd", datadist(d), envir = .GlobalEnv); options(datadist = "dd")
  res <- list()
  for (u in c(36, 60)) {
    f <- cph(Surv(time_m, event) ~ stage_f + risk_z, data = d, x = TRUE, y = TRUE, surv = TRUE, time.inc = u)
    set.seed(2026); cal <- calibrate(f, cmethod = "KM", method = "boot", u = u, m = floor(nrow(d) / 4), B = 300)
    res[[as.character(u)]] <- data.frame(cohort = cohort, horizon_m = u,
      predicted = cal[, "mean.predicted"], observed_KM = cal[, "KM"], observed_corrected = cal[, "KM.corrected"],
      L95 = cal[, "KM"] - 1.96 * cal[, "std.err"], U95 = cal[, "KM"] + 1.96 * cal[, "std.err"]) }
  do.call(rbind, res) }
CAL <- rbind(cal_plot(dT, "TCGA-COAD"), cal_plot(dG, "GSE39582"))
write.csv(CAL, out2("R2_TableB2_calibration_points.csv"), row.names = FALSE)
g <- ggplot(CAL, aes(predicted, observed_corrected)) +
  geom_abline(linetype = 2, colour = "grey50") +
  geom_errorbar(aes(ymin = pmax(L95, 0), ymax = pmin(U95, 1)), width = 0.01, colour = "grey60") +
  geom_point(aes(y = observed_KM), shape = 1, colour = "grey40") + geom_line() + geom_point() +
  facet_grid(paste0(horizon_m / 12, "-year survival") ~ cohort) + coord_equal(xlim = c(0.3, 1), ylim = c(0.3, 1)) +
  labs(x = "Predicted survival (stage + 5-gene score)", y = "Observed survival (Kaplan–Meier)",
       caption = "Filled points/line: bootstrap optimism-corrected (B = 300); open points: apparent") + theme_bw(base_size = 10)
ggsave(out2("R2_FigB_calibration.png"), g, width = 7, height = 6.5, dpi = 300)

## B3. Brier score and integrated Brier score (bootstrap cross-validation)
brier_tab <- function(d, cohort) {
  m0 <- coxph(Surv(time_m, event) ~ stage_f, data = d, x = TRUE)
  m1 <- coxph(Surv(time_m, event) ~ stage_f + risk_z, data = d, x = TRUE)
  set.seed(2026)
  sc <- Score(list(Stage = m0, `Stage + 5-gene score` = m1), formula = Surv(time_m, event) ~ 1, data = d,
              times = c(12, 36, 60), metrics = "brier", summary = "ibs", split.method = "bootcv", B = 200,
              null.model = TRUE, progress.bar = NULL)
  b <- as.data.frame(sc$Brier$score)
  data.frame(cohort = cohort, model = b$model, horizon_years = b$times / 12,
             Brier = round(b$Brier, 4), IBS = if ("IBS" %in% names(b)) round(b$IBS, 4) else NA) }
BR <- rbind(brier_tab(dT, "TCGA-COAD"), brier_tab(dG, "GSE39582"))
print(BR, row.names = FALSE)
write.csv(BR, out2("R2_TableB3_Brier.csv"), row.names = FALSE)

## ---------------- C. MYC ----------------
myc_cor <- function(d, xc, cohort) {
  r_genes <- sapply(c(G5, "risk_score"), function(g) cor(d$MYC, d[[g]], method = "spearman"))
  r_xc <- sapply(c("Epithelial cells", "StromaScore", "ImmuneScore"),
                 function(h) cor(d$MYC, as.numeric(xc[h, d$sample]), method = "spearman"))
  data.frame(cohort = cohort, variable = c(names(r_genes), paste0("xCell: ", names(r_xc))),
             rho_with_MYC = round(c(r_genes, r_xc), 2)) }
rdx <- function(f) { x <- read.csv(f, check.names = FALSE); rownames(x) <- x$cell_type; x[, -1] }
xc_t <- rdx("data/processed/xcell_tcga_coad.csv"); xc_g <- rdx("data/processed/xcell_gse39582.csv")
MYC_COR <- rbind(myc_cor(tc, xc_t, "TCGA-COAD"), myc_cor(gs, xc_g, "GSE39582"))
print(MYC_COR, row.names = FALSE)
write.csv(MYC_COR, out2("R2_TableC1_MYC_correlations.csv"), row.names = FALSE)

uni <- function(x, time, ev, cohort) { s <- summary(coxph(Surv(time, ev) ~ scale(x)))
  data.frame(cohort = cohort, HR_perSD = round(s$conf.int[1, 1], 2), L95 = round(s$conf.int[1, 3], 2),
             U95 = round(s$conf.int[1, 4], 2), p = signif(s$coefficients[1, 5], 3)) }
## LASSO with MYC forced in (penalty factor 0 for MYC) and an unpenalized 5 genes + MYC Cox model
pf <- ifelse(TME10 == "MYC", 0, 1)
set.seed(123)
cvF <- if (packageVersion("glmnet") >= "5.0") cv.glmnet(X10, y_tcga, family = "cox", nfolds = 10, penalty.factor = pf, cox.ties = "breslow") else
       cv.glmnet(X10, y_tcga, family = "cox", nfolds = 10, penalty.factor = pf)
bF <- setNames(as.numeric(coef(cvF, s = "lambda.min")), TME10)
set.seed(123); cv0 <- suppressWarnings(cvg(X10, y_tcga))
mF <- summary(coxph(y_tcga ~ ., data = as.data.frame(scale(X10[, c(G5, "MYC")]))))
MYC_MOD <- rbind(
  cbind(analysis = "Univariable Cox, MYC", uni(tc$MYC, tc$OS.time, tc$OS, "TCGA-COAD")),
  cbind(analysis = "Univariable Cox, MYC", uni(gs$MYC, gs$os_time, gs$os_event, "GSE39582")),
  data.frame(analysis = "5 genes + MYC, unpenalized Cox, MYC term", cohort = "TCGA-COAD",
             HR_perSD = round(mF$conf.int["MYC", 1], 2), L95 = round(mF$conf.int["MYC", 3], 2),
             U95 = round(mF$conf.int["MYC", 4], 2), p = signif(mF$coefficients["MYC", 5], 3)))
print(MYC_MOD, row.names = FALSE)
cat("\nLASSO with MYC forced (lambda.min): ", paste(sprintf("%s=%.3f", TME10[bF != 0], bF[bF != 0]), collapse = ", "),
    "\nMinimum CV partial-likelihood deviance: forced MYC =", round(min(cvF$cvm), 4),
    "| standard LASSO =", round(min(cv0$cvm), 4), "\n")
write.csv(MYC_MOD, out2("R2_TableC2_MYC_models.csv"), row.names = FALSE)
write.csv(data.frame(gene = TME10, standard = round(b_orig[TME10], 4), MYC_forced = round(bF, 4)),
          out2("R2_TableC3_MYC_forced_coefficients.csv"), row.names = FALSE)

## ---------------- D. Pre-specified, annotation-based hub-gene rule ----------------
## Rule (fixed before looking at outcome): among the 25 highest-degree nodes of the
## Cohort-1 PPI network, keep every gene annotated (GO BP, including descendant terms)
## to inflammatory response (GO:0006954) or extracellular matrix organization (GO:0030198).
top25 <- read.csv("data/processed/cohort1_top25_hubs.csv")$gene
go_ann <- suppressMessages(AnnotationDbi::select(org.Hs.eg.db, keys = top25, keytype = "SYMBOL",
                                                 columns = "GOALL"))
GO_RULE <- c(`inflammatory response` = "GO:0006954", `extracellular matrix organization` = "GO:0030198")
rule_tab <- data.frame(rank = seq_along(top25), gene = top25,
  inflammatory_response = top25 %in% go_ann$SYMBOL[go_ann$GOALL == GO_RULE[1]],
  ECM_organization      = top25 %in% go_ann$SYMBOL[go_ann$GOALL == GO_RULE[2]],
  in_curated_10 = top25 %in% TME10)
rule_tab$selected_by_rule <- rule_tab$inflammatory_response | rule_tab$ECM_organization
print(rule_tab, row.names = FALSE)
write.csv(rule_tab, out2("R2_TableD1_rule_based_gene_selection.csv"), row.names = FALSE)
Gr <- rule_tab$gene[rule_tab$selected_by_rule]
cat("\nRule-selected genes (", length(Gr), "):", paste(Gr, collapse = ", "),
    "\nOverlap with curated 10:", sum(Gr %in% TME10), "/ 10 (missed:", paste(setdiff(TME10, Gr), collapse = ", "), ")\n")

XR <- as.matrix(tc[, Gr]); GR <- as.matrix(gs[, Gr])
LR  <- lasso_fit(XR, y_tcga); LRz <- lasso_fit(zs(XR), y_tcga)
cat("Rule set, LASSO raw  :", paste(sprintf("%s=%.3f", Gr[LR$b != 0], LR$b[LR$b != 0]), collapse = ", "), "\n")
cat("Rule set, LASSO z    :", paste(sprintf("%s=%.3f", Gr[LRz$b != 0], LRz$b[LRz$b != 0]), collapse = ", "), "\n")
## seed stability of the rule-based model
S <- 100; selR <- t(sapply(1:S, function(s) { set.seed(s); as.numeric(coef(suppressWarnings(cvg(XR, y_tcga)), s = "lambda.min")) != 0 }))
colnames(selR) <- Gr
cat("Rule set: null models in", sum(rowSums(selR) == 0), "/ 100 seeds; selection frequency (%):\n")
print(sort(round(100 * colMeans(selR)), decreasing = TRUE))
RULE <- rbind(
  evaluate_score(XR %*% LR$b, tc$OS.time, tc$OS, tc$stage_binary, TT_TCGA, "Rule-based, raw | TCGA (apparent)"),
  evaluate_score(GR %*% LR$b, gs$os_time, gs$os_event, gs$stage_binary, TT_GSE, "Rule-based, raw | GSE39582"),
  evaluate_score(zs(XR) %*% LRz$b, tc$OS.time, tc$OS, tc$stage_binary, TT_TCGA, "Rule-based, z-score | TCGA (apparent)"),
  evaluate_score(zs(GR) %*% LRz$b, gs$os_time, gs$os_event, gs$stage_binary, TT_GSE, "Rule-based, z-score | GSE39582"))
print(RULE, digits = 3, row.names = FALSE)
write.csv(RULE, out2("R2_TableD2_rule_based_model_performance.csv"), row.names = FALSE)
write.csv(data.frame(gene = Gr, coef_raw = round(LR$b, 4), coef_z = round(LRz$b, 4),
                     seed_selection_pct = round(100 * colMeans(selR))),
          out2("R2_TableD3_rule_based_coefficients.csv"), row.names = FALSE)
sink()
cat("\nDone. Outputs in results/revision2/\n")
