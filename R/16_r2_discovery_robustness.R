## ============================================================
## 16_r2_discovery_robustness.R              (second revision, R2)
## Needs results/cohort1_expr.rds and results/cohort2_expr.rds
## (run R/01 and R/02 first; they download the six GEO series).
##  A. Overlap of the two discovery DEG lists (Jaccard, Venn,
##     direction concordance, correlation of log2FC)
##  B. Design-matched comparison: 100 random subsamples with equal
##     tumour and normal numbers in each cohort (and Cohort-2 without
##     the paired GSE32323) -> DEGs -> STRING degree -> top-25 hubs
##  C. Bootstrap stability of the hub-gene rankings (B = 200)
## Outputs: results/revision2/R2_*.csv / .png
## ============================================================
suppressPackageStartupMessages({
  library(limma); library(STRINGdb); library(igraph); library(AnnotationDbi); library(hgu133plus2.db)
})
dir.create("results/revision2", recursive = TRUE, showWarnings = FALSE)
out2 <- function(f) file.path("results/revision2", f)
sink(out2("16_log.txt"), split = TRUE)
TME10 <- c("IL6","IL1B","CXCL8","MYC","PTGS2","COL1A1","IL1A","TIMP1","CXCL12","MMP3")
K2    <- c("MYC","CDK1","CCNB1","TOP2A","CD44","CCNA2","AURKA","CHEK1","MAD2L1","KIF23")

C1 <- readRDS("results/cohort1_expr.rds"); C2 <- readRDS("results/cohort2_expr.rds")
probes <- union(rownames(C1$combat), rownames(C2$combat))
p2s <- suppressMessages(AnnotationDbi::mapIds(hgu133plus2.db, probes, "SYMBOL", "PROBEID", multiVals = "first"))

## STRING v12.0 full network, combined score >= 400 (same settings as R/01-02)
sdb <- STRINGdb$new(version = "12.0", species = 9606, score_threshold = 400, network_type = "full", input_directory = "data/raw")
syms <- unique(na.omit(p2s))
mp <- sdb$map(data.frame(gene = syms), "gene", removeUnmappedRows = TRUE)
mp <- mp[!duplicated(mp$gene), ]
s2id <- setNames(mp$STRING_id, mp$gene)
G <- simplify(as.undirected(sdb$get_graph()))
cat("STRING graph:", vcount(G), "nodes,", ecount(G), "edges\n")

## ---- core: limma -> DEG symbols -> degree in the induced STRING subnetwork ----
deg_genes <- function(E, grp, block = NULL) {
  d <- model.matrix(~ grp)
  fit <- if (is.null(block)) eBayes(lmFit(E, d)) else {
    cor <- duplicateCorrelation(E, d, block = block)$consensus.correlation
    eBayes(lmFit(E, d, block = block, correlation = cor)) }
  tt <- topTable(fit, coef = 2, number = Inf, adjust.method = "BH")
  sig <- tt[tt$adj.P.Val < 0.05 & abs(tt$logFC) > 1, ]
  s <- p2s[rownames(sig)]; keep <- !is.na(s) & !duplicated(s)
  list(genes = unname(s[keep]), lfc = setNames(sig$logFC[keep], s[keep]), all = tt) }
hub_rank <- function(genes) {
  ids <- intersect(unique(s2id[genes[genes %in% names(s2id)]]), V(G)$name)
  sg <- induced_subgraph(G, ids)
  dg <- degree(sg); names(dg) <- mp$gene[match(names(dg), mp$STRING_id)]
  sort(dg, decreasing = TRUE) }
jac <- function(a, b) length(intersect(a, b)) / length(union(a, b))

## ---------------- A. Overlap of the full-cohort DEG lists ----------------
grp1 <- factor(C1$group, levels = c("Normal","Tumor")); grp2 <- factor(C2$group, levels = c("Normal","Tumor"))
D1 <- deg_genes(C1$combat, grp1); D2 <- deg_genes(C2$combat, grp2)
both <- intersect(D1$genes, D2$genes)
conc <- mean(sign(D1$lfc[both]) == sign(D2$lfc[both]))
## log2FC correlation over all genes measured in both cohorts (one probe per gene: highest |t| in Cohort-1)
f1 <- D1$all; f1$sym <- p2s[rownames(f1)]; f1 <- f1[!is.na(f1$sym), ]; f1 <- f1[order(-abs(f1$t)), ]; f1 <- f1[!duplicated(f1$sym), ]
f2 <- D2$all[rownames(f1)[rownames(f1) %in% rownames(D2$all)], ]
r_lfc <- cor(f1[rownames(f2), "logFC"], f2$logFC, method = "pearson")
H1 <- hub_rank(D1$genes); H2 <- hub_rank(D2$genes)
OV <- data.frame(
  measure = c("DEG genes, Cohort-1", "DEG genes, Cohort-2", "Shared DEG genes", "Jaccard index (DEG genes)",
              "Same direction among shared DEGs, %", "Pearson r of log2FC, all genes",
              "Shared genes among top-25 hubs", "Jaccard index (top-25 hubs)"),
  value = c(length(D1$genes), length(D2$genes), length(both), round(jac(D1$genes, D2$genes), 3),
            round(100 * conc, 1), round(r_lfc, 3),
            length(intersect(names(H1)[1:25], names(H2)[1:25])), round(jac(names(H1)[1:25], names(H2)[1:25]), 3)))
print(OV, row.names = FALSE)
cat("Top-25 hubs, Cohort-1:", paste(names(H1)[1:25], collapse = ", "), "\n")
cat("Top-25 hubs, Cohort-2:", paste(names(H2)[1:25], collapse = ", "), "\n")
write.csv(OV, out2("R2_Table16A_DEG_overlap.csv"), row.names = FALSE)
png(out2("R2_Fig16A_DEG_Venn.png"), width = 1600, height = 1400, res = 300)
U <- union(D1$genes, D2$genes)
vennDiagram(cbind(`Cohort-1` = U %in% D1$genes, `Cohort-2` = U %in% D2$genes), circle.col = c("#2166AC","#B2182B"), cex = 0.9)
dev.off()

## ---------------- B. Design-matched subsampling ----------------
## Equal tumour and normal numbers per cohort, sampled within dataset so that every
## dataset contributes both groups; B = 100. Cohort-2 is also analysed without GSE32323
## (the only paired series), so that both cohorts are unpaired designs.
balanced_idx <- function(grp, batch) {
  unlist(lapply(split(seq_along(grp), batch), function(ix) {
    t <- ix[grp[ix] == "Tumor"]; n <- ix[grp[ix] == "Normal"]; k <- min(length(t), length(n))
    c(t[sample.int(length(t), k)], n[sample.int(length(n), k)]) })) }
run_sub <- function(C, grp, label, B = 100, drop_batch = NULL) {
  keep <- if (is.null(drop_batch)) rep(TRUE, length(grp)) else C$batch != drop_batch
  E <- C$combat[, keep]; g <- droplevels(grp[keep]); b <- droplevels(C$batch[keep])
  set.seed(2026)
  lapply(seq_len(B), function(i) { ix <- balanced_idx(g, b); D <- deg_genes(E[, ix], g[ix])
    list(label = label, n = length(ix), genes = D$genes, top25 = names(hub_rank(D$genes))[1:25]) }) }
S1  <- run_sub(C1, grp1, "Cohort-1, balanced")
S2  <- run_sub(C2, grp2, "Cohort-2, balanced")
S2u <- run_sub(C2, grp2, "Cohort-2 without GSE32323, balanced", drop_batch = "GSE32323")
summ <- function(S, ref) data.frame(design = S[[1]]$label, n_samples = S[[1]]$n,
  median_DEGs = median(sapply(S, function(x) length(x$genes))),
  TME10_in_top25_median = median(sapply(S, function(x) sum(TME10 %in% x$top25))),
  K2_in_top25_median    = median(sapply(S, function(x) sum(K2 %in% x$top25))))
SUM <- rbind(summ(S1), summ(S2), summ(S2u))
pair_j <- function(A, Bs) sapply(seq_along(A), function(i) c(deg = jac(A[[i]]$genes, Bs[[i]]$genes), hub = jac(A[[i]]$top25, Bs[[i]]$top25)))
J12 <- pair_j(S1, S2); J12u <- pair_j(S1, S2u)
JS <- data.frame(comparison = c("Cohort-1 vs Cohort-2 (balanced)", "Cohort-1 vs Cohort-2 without GSE32323 (balanced)"),
  DEG_Jaccard_median = round(c(median(J12["deg", ]), median(J12u["deg", ])), 3),
  DEG_Jaccard_IQR = c(paste(round(quantile(J12["deg", ], c(.25, .75)), 3), collapse = "–"), paste(round(quantile(J12u["deg", ], c(.25, .75)), 3), collapse = "–")),
  hub_Jaccard_median = round(c(median(J12["hub", ]), median(J12u["hub", ])), 3))
print(SUM, row.names = FALSE); print(JS, row.names = FALSE)
freq <- function(S) sort(table(unlist(lapply(S, `[[`, "top25"))) / length(S) * 100, decreasing = TRUE)
fr <- list(C1 = freq(S1), C2 = freq(S2), C2u = freq(S2u))
FR <- data.frame(gene = union(TME10, K2))
for (k in names(fr)) FR[[paste0("top25_pct_", k)]] <- as.numeric(fr[[k]][FR$gene]); FR[is.na(FR)] <- 0
print(FR, row.names = FALSE)
write.csv(SUM, out2("R2_Table16B_design_matched_summary.csv"), row.names = FALSE)
write.csv(JS, out2("R2_Table16B_design_matched_jaccard.csv"), row.names = FALSE)
write.csv(FR, out2("R2_Table16B_design_matched_gene_frequency.csv"), row.names = FALSE)

## ---------------- C. Bootstrap stability of hub rankings ----------------
boot_hubs <- function(C, grp, H, label, B = 200) {
  set.seed(2026)
  ranks <- sapply(seq_len(B), function(i) {
    ix <- unlist(lapply(split(seq_along(grp), grp), function(v) v[sample.int(length(v), replace = TRUE)]))
    h <- hub_rank(deg_genes(C$combat[, ix], grp[ix])$genes)
    r <- match(names(H)[1:25], names(h)); r[is.na(r)] <- Inf; r })
  data.frame(cohort = label, gene = names(H)[1:25], original_rank = 1:25,
             top25_pct = round(100 * rowMeans(ranks <= 25), 1),
             top10_pct = round(100 * rowMeans(ranks <= 10), 1),
             median_rank = apply(ranks, 1, median),
             rank_IQR = apply(ranks, 1, function(r) paste(quantile(r, c(.25, .75), names = FALSE), collapse = "–"))) }
BH1 <- boot_hubs(C1, grp1, H1, "Cohort-1"); BH2 <- boot_hubs(C2, grp2, H2, "Cohort-2")
print(BH1, row.names = FALSE); print(BH2, row.names = FALSE)
cat("Curated TME genes in Cohort-1 top-25 (bootstrap %):\n"); print(BH1[BH1$gene %in% TME10, c("gene","top25_pct","median_rank")], row.names = FALSE)
write.csv(rbind(BH1, BH2), out2("R2_Table16C_hub_bootstrap.csv"), row.names = FALSE)
sink()
cat("\nDone. Outputs in results/revision2/\n")
