## ============================================================
## 15_r2_xcell_purity_null.R                 (second revision, R2)
## Reviewer R2 comment 2.7 (xCell: purity adjustment, null model) and
## a random-signature null for prognostic value (Venet et al. 2011).
##  A. Tumour purity: TCGA-COAD = consensus purity estimate (CPE,
##     Aran et al. 2015, TCGAbiolinks::Tumor.purity); GSE39582 = ESTIMATE
##     (tidyestimate, Affymetrix mode) from the GEO series matrix.
##  B. Purity-adjusted (partial Spearman) correlations of the risk score
##     with xCell cell types; Cox models adjusted for stage and purity.
##  C. Null model: 1,000 random 5-gene scores built with the same weights
##     from genome-wide expression -> distribution of their correlation
##     with stromal xCell types and of their prognostic HR.
## Outputs: results/revision2/R2_Table15*.csv, R2_Fig15_null.png
## ============================================================
source("R/00_helpers.R")
suppressPackageStartupMessages({ library(GEOquery); library(Biobase); library(tidyestimate); library(ggplot2) })
SERIES  <- "D:/1-Kisisel/1-Akademik/5-Yayinlar/29-Col-Can/GSE39582_series_matrix.txt.gz"
DO_TCGA_EXPR <- TRUE     # TCGA null model needs the Xena STAR-FPKM matrix (~ same download as R/03)
dir.create("results/revision2", recursive = TRUE, showWarnings = FALSE)
out2 <- function(f) file.path("results/revision2", f)
sink(out2("15_log.txt"), split = TRUE)
rdx <- function(f) { x <- read.csv(f, check.names = FALSE); rownames(x) <- x$cell_type; as.matrix(x[, -1]) }
xc_t <- rdx("data/processed/xcell_tcga_coad.csv")[, tc$sample]
xc_g <- rdx("data/processed/xcell_gse39582.csv")[, gs$sample]
KEY <- c("MSC", "Pericytes", "ly Endothelial cells", "mv Endothelial cells", "StromaScore",
         "Macrophages M2", "Smooth muscle", "ImmuneScore", "Epithelial cells")

## ---------------- A. Tumour purity ----------------
data(Tumor.purity, package = "TCGAbiolinks")
tp <- Tumor.purity; tp$CPE <- as.numeric(sub(",", ".", tp$CPE))
tc$purity <- tp$CPE[match(substr(tc$sample, 1, 16), substr(tp$Sample.ID, 1, 16))]
cat("TCGA samples with CPE purity:", sum(!is.na(tc$purity)), "/", nrow(tc), "\n")

g  <- getGEO(filename = SERIES); fd <- fData(g)
sym <- sub(" ///.*$", "", as.character(fd[["Gene Symbol"]]))
E  <- exprs(g)[, gs$sample]; ok <- !is.na(sym) & sym != ""
E  <- E[ok, ]; sym <- sym[ok]
mx <- rowMeans(E); keep <- tapply(seq_along(sym), sym, function(i) i[which.max(mx[i])])
Eg <- E[unlist(keep), ]; rownames(Eg) <- names(keep)            # gene-level, highest mean probe
est <- Eg |> as.data.frame() |>
  filter_common_genes(id = "hgnc_symbol", tidy = FALSE, tell_missing = FALSE, find_alias = TRUE) |>
  estimate_score(is_affymetrix = TRUE)
gs$purity <- est$purity[match(gs$sample, est$sample)]
cat("GSE39582 ESTIMATE purity: median", round(median(gs$purity, na.rm = TRUE), 2), "\n")
cat("Spearman rho, risk score vs purity: TCGA", round(cor(tc$risk_score, tc$purity, method = "spearman", use = "complete"), 2),
    "| GSE39582", round(cor(gs$risk_score, gs$purity, method = "spearman", use = "complete"), 2), "\n")

## ---------------- B. Purity-adjusted correlations and Cox ----------------
pcor_s <- function(x, y, z) { ok <- complete.cases(x, y, z)
  rx <- resid(lm(rank(x[ok]) ~ rank(z[ok]))); ry <- resid(lm(rank(y[ok]) ~ rank(z[ok])))
  ct <- cor.test(rx, ry); c(rho = unname(ct$estimate), p = ct$p.value) }
adj_tab <- function(d, xc, cohort) {
  r <- t(sapply(rownames(xc), function(ct) {
    raw <- cor(d$risk_score, xc[ct, ], method = "spearman"); pc <- pcor_s(d$risk_score, xc[ct, ], d$purity)
    c(rho_raw = raw, rho_purity_adj = pc[["rho"]], p_adj = pc[["p"]]) }))
  data.frame(cohort = cohort, cell_type = rownames(xc), round(r[, 1:2], 3), p_adj = signif(r[, 3], 3),
             FDR_adj = signif(p.adjust(r[, 3], "BH"), 3)) }
ADJ <- rbind(adj_tab(tc, xc_t, "TCGA-COAD"), adj_tab(gs, xc_g, "GSE39582"))
print(ADJ[ADJ$cell_type %in% KEY, ], row.names = FALSE)
write.csv(ADJ, out2("R2_Table15B_xCell_purity_adjusted.csv"), row.names = FALSE)
cox_p <- function(time, ev, d, cohort) {
  s <- summary(coxph(Surv(time, ev) ~ scale(risk_score) + stage_f + scale(purity), data = d))
  data.frame(cohort = cohort, term = c("Risk score (per SD)", "Stage III–IV", "Purity (per SD)"),
             HR = round(s$conf.int[, 1], 2), L95 = round(s$conf.int[, 3], 2), U95 = round(s$conf.int[, 4], 2),
             p = signif(s$coefficients[, 5], 3), n = s$n) }
COXP <- rbind(cox_p(tc$OS.time, tc$OS, tc, "TCGA-COAD"), cox_p(gs$os_time, gs$os_event, gs, "GSE39582"))
print(COXP, row.names = FALSE)
write.csv(COXP, out2("R2_Table15B_cox_purity_adjusted.csv"), row.names = FALSE)

## ---------------- C. Random 5-gene null model ----------------
## Score = sum_k b_k * z(gene_k) with the published weights b (b_orig[G5]); random genes are drawn
## from all expressed genes (mean expression above the 25th percentile), N = 1,000.
null_model <- function(Eg, xc, time, ev, cohort, N = 1000) {
  Eg <- Eg[rowMeans(Eg) > quantile(rowMeans(Eg), 0.25), ]
  Z <- t(scale(t(Eg))); b <- b_orig[G5]
  obs <- as.numeric(b %*% Z[G5, ])
  stat <- function(s) c(sapply(c("MSC","Pericytes","StromaScore"), function(ct) cor(s, xc[ct, ], method = "spearman")),
                        logHR = unname(coef(coxph(Surv(time, ev) ~ scale(s)))))
  set.seed(2026)
  nul <- t(replicate(N, stat(as.numeric(b %*% Z[sample(rownames(Z), 5), ]))))
  o <- stat(obs)
  res <- data.frame(cohort = cohort, statistic = c("rho MSC","rho Pericytes","rho StromaScore","HR per SD"),
    observed = round(c(o[1:3], exp(o[4])), 3),
    null_median = round(c(apply(nul[, 1:3], 2, median), exp(median(nul[, 4]))), 3),
    null_95pct = round(c(apply(nul[, 1:3], 2, quantile, 0.95), exp(quantile(nul[, 4], 0.95))), 3),
    empirical_p = round(c(colMeans(sweep(nul[, 1:3], 2, o[1:3], ">=")), mean(nul[, 4] >= o[4])), 3))
  list(res = res, nul = data.frame(cohort = cohort, nul, check.names = FALSE), obs = o) }
NG <- null_model(Eg, xc_g, gs$os_time, gs$os_event, "GSE39582")
NL <- list(NG)
if (DO_TCGA_EXPR) {
  suppressPackageStartupMessages(library(UCSCXenaTools)); options(timeout = 3600)
  q <- XenaGenerate(subset = XenaCohorts == "GDC TCGA Colon Cancer (COAD)") |> XenaFilter(filterDatasets = "star_fpkm.tsv$")
  ex <- as.data.frame(XenaPrepare(XenaDownload(XenaQuery(q))))
  M <- as.matrix(ex[, -1]); rownames(M) <- sub("\\..*$", "", ex[[1]])
  M <- M[, tc$sample]
  ens2s <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db::org.Hs.eg.db, rownames(M), "SYMBOL", "ENSEMBL"))
  ok <- !is.na(ens2s); M <- M[ok, ]; s2 <- ens2s[ok]
  k2 <- tapply(seq_along(s2), s2, function(i) i[which.max(rowMeans(M[i, , drop = FALSE]))])
  Mt <- M[unlist(k2), ]; rownames(Mt) <- names(k2)
  NL[[2]] <- null_model(Mt, xc_t, tc$OS.time, tc$OS, "TCGA-COAD")
}
NULLRES <- do.call(rbind, lapply(NL, `[[`, "res")); print(NULLRES, row.names = FALSE)
write.csv(NULLRES, out2("R2_Table15C_random_signature_null.csv"), row.names = FALSE)
pd <- do.call(rbind, lapply(NL, function(x) data.frame(cohort = x$nul$cohort, value = x$nul$`rho MSC`, obs = x$obs[1], stat = "Spearman rho with xCell MSC")))
pd <- rbind(pd, do.call(rbind, lapply(NL, function(x) data.frame(cohort = x$nul$cohort, value = exp(x$nul$logHR), obs = exp(x$obs[4]), stat = "HR per SD"))))
gg <- ggplot(pd, aes(value)) + geom_histogram(bins = 40, fill = "grey75", colour = "grey40", linewidth = 0.2) +
  geom_vline(aes(xintercept = obs), colour = "#B2182B", linewidth = 0.8) + facet_wrap(cohort ~ stat, scales = "free", ncol = 2) +
  labs(x = "Value for 1,000 random 5-gene scores (red line: 5-gene score)", y = "Count") + theme_bw(base_size = 10)
ggsave(out2("R2_Fig15_null_model.png"), gg, width = 7, height = 2.8 * length(NL), dpi = 300)
sink()
cat("\nDone. Outputs in results/revision2/\n")
