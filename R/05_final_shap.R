# 05_final_shap.R -- SHAP analysis on the 197 normal samples (5 steps). DESCRIPTIVE: the final model is fitted on all
# 215 samples, so nothing here is a performance estimate. Stability (step 4) is the honest check.
# Needs ablation_215.rds from 03 (for pair stability). Packages: ggplot2, pheatmap (install.packages if missing).
source("00_common.R")   # run from the folder that holds the scripts and data files
suppressPackageStartupMessages({ library(ggplot2); library(pheatmap) })

## STEP 1 -- final model on all 197 samples (CpGs chosen by limma on all 197; descriptive only)
cp <- select_top(Mn, yn); Xall <- t(Mn[cp, ]); p <- ncol(Xall)
final <- fit_xgb(Xall, yn)
cat("Step 1: final XGBoost fitted on", nrow(Xall), "samples x", p, "CpGs\n")

## STEP 2 -- single-CpG importance (mean |SHAP|)
contrib <- predict(final, xgb.DMatrix(Xall), predcontrib = TRUE)[, 1:p]; colnames(contrib) <- colnames(Xall)
imp <- sort(colMeans(abs(contrib)), decreasing = TRUE)
top_imp <- data.frame(CpG = names(imp)[1:20], mean_abs_SHAP = round(imp[1:20], 4)); print(top_imp, row.names = FALSE)
ggsave("shap_importance_top20.png", ggplot(top_imp, aes(reorder(CpG, mean_abs_SHAP), mean_abs_SHAP)) + geom_col(fill = "steelblue") +
         coord_flip() + labs(x = NULL, y = "mean |SHAP| (years)", title = "Top 20 CpGs, final model (197 normal samples)") + theme_minimal(),
       width = 7, height = 6, dpi = 150)

## STEP 3 -- interaction strengths and top pairs
arr <- predict(final, xgb.DMatrix(Xall), predinteraction = TRUE)[, 1:p, 1:p]
m <- apply(abs(arr), c(2, 3), mean); dimnames(m) <- list(colnames(Xall), colnames(Xall))
share_off <- (sum(m) - sum(diag(m))) / sum(m)
cat(sprintf("\nStep 3: share of mean |SHAP| mass in interaction (off-diagonal) terms: %.1f%%\n", 100 * share_off))
ut <- which(upper.tri(m), arr.ind = TRUE)
pairs_df <- data.frame(CpG1 = rownames(m)[ut[, 1]], CpG2 = colnames(m)[ut[, 2]], strength = m[ut], stringsAsFactors = FALSE)
pairs_df <- pairs_df[order(-pairs_df$strength), ]; top_pairs20 <- head(pairs_df, 20); print(top_pairs20, row.names = FALSE)
write.csv(head(pairs_df, 100), "final_top_pairs_215.csv", row.names = FALSE)
hubs <- sort(table(c(top_pairs20$CpG1, top_pairs20$CpG2)), decreasing = TRUE); cat("\nCpGs recurring in the top-20 pairs (hubs):\n"); print(head(hubs, 8))

## STEP 4 -- stability across folds (limma + model refit inside each training fold)
set.seed(42); trl <- createMultiFolds(yn, k = 5, times = 2)
fold_top <- lapply(trl, function(tr) {
  cpf <- select_top(Mn[, tr], yn[tr]); Xt <- t(Mn[cpf, tr]); mod <- fit_xgb(Xt, yn[tr])
  ct <- predict(mod, xgb.DMatrix(Xt), predcontrib = TRUE)[, seq_along(cpf)]; colnames(ct) <- cpf
  names(sort(colMeans(abs(ct)), decreasing = TRUE))[1:20] })
freq <- sort(table(unlist(fold_top)), decreasing = TRUE)
cat("\nStep 4a: share of the final top-20 CpGs that are also in each fold's top-20:\n")
print(round(sapply(fold_top, function(f) mean(names(imp)[1:20] %in% f)), 2))
cat("CpGs in the top-20 in the most folds (of", length(trl), "):\n"); print(head(freq, 10))
if (file.exists("ablation_215.rds")) {
  ab <- readRDS("ablation_215.rds")$pairs
  key <- function(a, b) paste(pmin(a, b), pmax(a, b)); fin <- key(top_pairs20$CpG1, top_pairs20$CpG2)
  ov <- sapply(ab, function(d) sum(fin %in% key(d$a, d$b)))
  cat("\nStep 4b: final top-20 pairs found in each fold's top-10 pairs (counts):\n"); print(ov)
}

## STEP 5 -- heatmap, network table, gene mapping
sel <- unique(c(top_pairs20$CpG1, top_pairs20$CpG2)); sel <- head(sel, 30)
hm <- m[sel, sel]; diag(hm) <- 0
png("interaction_heatmap_215.png", width = 1100, height = 1000, res = 130)
pheatmap(hm, main = "Mean |SHAP interaction|, top pair CpGs (197 normal samples)", fontsize = 8); dev.off()
write.csv(head(pairs_df, 50), "network_edges_215.csv", row.names = FALSE)
try({
  library(GEOquery); gpl <- Table(getGEO("GPL8490"))
  col <- function(pat) { x <- grep(pat, colnames(gpl), ignore.case = TRUE, value = TRUE); if (length(x)) x[1] else NA }
  c_gene <- col("symbol|gene_sym|^gene$"); c_chr <- col("^chr")
  ann <- data.frame(CpG = gpl$ID, gene = if (!is.na(c_gene)) gpl[[c_gene]] else NA, chr = if (!is.na(c_chr)) gpl[[c_chr]] else NA)
  gm <- ann[match(unique(c(names(imp)[1:20], sel)), ann$CpG), ]
  gm$mean_abs_SHAP <- round(imp[gm$CpG], 4); print(gm, row.names = FALSE); write.csv(gm, "gene_map_215.csv", row.names = FALSE)
}, silent = FALSE)
cat("\nDone. Files: shap_importance_top20.png, interaction_heatmap_215.png, final_top_pairs_215.csv, network_edges_215.csv, gene_map_215.csv\n")
cat("Report pair-level results as exploratory unless Step 4 shows they recur across folds.\n")
