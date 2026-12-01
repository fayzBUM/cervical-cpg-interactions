# 03_interaction_ablation.R -- do the top SHAP interaction pairs carry predictive value?
# Pairs are chosen INSIDE each training fold (never from the test samples).
source("00_common.R")   # run from the folder that holds the scripts and data files
K <- 10          # number of top pairs per fold
n_rand <- 5      # random control sets per fold
top_pairs_fold <- function(model, Xtr, K) {
  p <- ncol(Xtr)
  arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:p, 1:p, drop = FALSE]), c(2, 3), mean)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
set.seed(42)
trl <- createMultiFolds(yn, k = 5, times = 2)
pairs_all <- list()
res <- do.call(rbind, lapply(names(trl), function(nm) {
  tr <- trl[[nm]]; te <- setdiff(seq_along(yn), tr)
  cp <- select_top(Mn[, tr], yn[tr]); Xtr <- t(Mn[cp, tr]); Xte <- t(Mn[cp, te])
  full <- fit_xgb(Xtr, yn[tr]); m_full <- mae(predict(full, xgb.DMatrix(Xte)), yn[te])
  tp <- top_pairs_fold(full, Xtr, K); pairs_all[[nm]] <<- tp
  S <- unique(c(tp$a, tp$b)); keepc <- setdiff(colnames(Xtr), S)
  m_drop <- mae(predict(fit_xgb(Xtr[, keepc], yn[tr]), xgb.DMatrix(Xte[, keepc])), yn[te])
  m_rand <- mean(replicate(n_rand, {
    R <- sample(setdiff(colnames(Xtr), S), length(S)); kc <- setdiff(colnames(Xtr), R)
    mae(predict(fit_xgb(Xtr[, kc], yn[tr]), xgb.DMatrix(Xte[, kc])), yn[te]) }))
  en0 <- fit_en(Xtr, yn[tr]); m_en0 <- mae(as.numeric(predict(en0, Xte, s = en0$lambda.min)), yn[te])
  prod_tr <- sapply(seq_len(nrow(tp)), function(i) Xtr[, tp$a[i]] * Xtr[, tp$b[i]])
  prod_te <- sapply(seq_len(nrow(tp)), function(i) Xte[, tp$a[i]] * Xte[, tp$b[i]])
  colnames(prod_tr) <- colnames(prod_te) <- paste0("int", seq_len(nrow(tp)))
  en1 <- fit_en(cbind(Xtr, prod_tr), yn[tr]); m_en1 <- mae(as.numeric(predict(en1, cbind(Xte, prod_te), s = en1$lambda.min)), yn[te])
  data.frame(fold = nm, xgb_full = m_full, xgb_drop_pair_cpgs = m_drop, xgb_drop_random_cpgs = m_rand,
             en_plain = m_en0, en_plus_pair_terms = m_en1)
}))
cat("\n== Interaction ablation (MAE, years; mean over folds) ==\n"); print(round(colMeans(res[, -1]), 3))
cat("\nIncrease when dropping the pair CpGs minus increase when dropping random CpGs:",
    round(mean(res$xgb_drop_pair_cpgs - res$xgb_full) - mean(res$xgb_drop_random_cpgs - res$xgb_full), 3), "\n")
cat("EN improvement from adding explicit pair terms (plain - with terms):",
    round(mean(res$en_plain - res$en_plus_pair_terms), 3), " (SD across folds:", round(sd(res$en_plain - res$en_plus_pair_terms), 3), ")\n")
cat("Folds are not independent: report means/SDs, not p-values.\n")
# stable pairs across folds (for the genomic-context step)
allp <- do.call(rbind, pairs_all); allp$key <- paste(pmin(allp$a, allp$b), pmax(allp$a, allp$b))
stab <- sort(table(allp$key), decreasing = TRUE)
cat("\nPairs appearing in the top", K, "in the most folds:\n"); print(head(stab, 15))
saveRDS(list(res = res, pairs = pairs_all, stability = stab), "ablation_215.rds")
write.csv(res, "ablation_215_folds.csv", row.names = FALSE)
