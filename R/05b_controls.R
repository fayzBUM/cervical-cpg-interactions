# 05b_controls.R -- two controls for the interaction results.
#  PART 1: is the "share of attribution in interaction terms" (45.5%) larger than expected for an ADDITIVE truth or pure noise?
#  PART 2: matched ablation -- do the top-pair CpGs hurt more than equally important non-pair CpGs, and do the SELECTED pairs
#          help Elastic Net more than random re-pairings of the same CpGs?
source("00_common.R")   # run from the folder that holds the scripts and data files

## ---------------- PART 1 ----------------
cp <- select_top(Mn, yn); Xall <- t(Mn[cp, ]); p <- ncol(Xall); n <- nrow(Xall)
int_stats <- function(model) {
  arr <- predict(model, xgb.DMatrix(Xall), predinteraction = TRUE)[, 1:p, 1:p]
  m <- apply(abs(arr), c(2, 3), mean); off <- m; diag(off) <- 0
  c(share_off = (sum(m) - sum(diag(m))) / sum(m), max_pair = max(off), max_main = max(diag(m)))
}
set.seed(42)
obs <- int_stats(fit_xgb(Xall, yn))
en  <- cv.glmnet(Xall, yn, alpha = 0.5, nfolds = 5); fit_add <- as.numeric(predict(en, Xall, s = en$lambda.min))
sd_res <- sd(yn - fit_add)
add <- t(sapply(1:5, function(i) int_stats(fit_xgb(Xall, fit_add + rnorm(n, 0, sd_res)))))   # additive truth + noise
prm <- t(sapply(1:3, function(i) int_stats(fit_xgb(Xall, sample(yn)))))                       # pure noise
fmt <- function(x) data.frame(share_interaction = mean(x[, "share_off"]), max_pair = mean(x[, "max_pair"]),
                              max_main = mean(x[, "max_main"]), pair_to_main_ratio = mean(x[, "max_pair"] / x[, "max_main"]))
part1 <- rbind(observed = fmt(rbind(obs)), additive_simulation = fmt(add), shuffled_age = fmt(prm))
cat("\n== PART 1: interaction share vs nulls (same 300 CpGs, same model settings) ==\n"); print(round(part1, 3))
cat("If 'observed' is close to 'additive_simulation', the interaction share says nothing about real interactions.\n")

## ---------------- PART 2 ----------------
top_pairs_fold <- function(model, Xtr, K) {
  pp <- ncol(Xtr); arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:pp, 1:pp, drop = FALSE]), c(2, 3), mean)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
match_set <- function(S, imp) {                    # for each CpG in S pick the unused non-S CpG with the closest importance
  pool <- setdiff(names(imp), S); out <- character(0)
  for (s in S) { j <- which.min(abs(imp[pool] - imp[s])); out <- c(out, pool[j]); pool <- pool[-j] }
  out
}
K <- 10; set.seed(42); trl <- createMultiFolds(yn, k = 5, times = 2)
res2 <- do.call(rbind, lapply(names(trl), function(nm) {
  tr <- trl[[nm]]; te <- setdiff(seq_along(yn), tr)
  cpf <- select_top(Mn[, tr], yn[tr]); Xtr <- t(Mn[cpf, tr]); Xte <- t(Mn[cpf, te])
  full <- fit_xgb(Xtr, yn[tr]); m_full <- mae(predict(full, xgb.DMatrix(Xte)), yn[te])
  ct <- predict(full, xgb.DMatrix(Xtr), predcontrib = TRUE)[, seq_along(cpf)]; colnames(ct) <- cpf
  imp <- colMeans(abs(ct)); tp <- top_pairs_fold(full, Xtr, K); S <- unique(c(tp$a, tp$b)); T <- match_set(S, imp)
  drop_mae <- function(D) { kc <- setdiff(colnames(Xtr), D); mae(predict(fit_xgb(Xtr[, kc], yn[tr]), xgb.DMatrix(Xte[, kc])), yn[te]) }
  inc_pair <- drop_mae(S) - m_full; inc_match <- drop_mae(T) - m_full
  # Elastic Net: selected pair terms vs random re-pairings of the SAME CpGs
  prod_mat <- function(X, P) { M <- sapply(seq_len(nrow(P)), function(i) X[, P$a[i]] * X[, P$b[i]]); colnames(M) <- paste0("int", seq_len(nrow(P))); M }
  en_mae <- function(P) { e <- cv.glmnet(cbind(Xtr, prod_mat(Xtr, P)), yn[tr], alpha = 0.5, nfolds = 5)
    mae(as.numeric(predict(e, cbind(Xte, prod_mat(Xte, P)), s = e$lambda.min)), yn[te]) }
  e0 <- cv.glmnet(Xtr, yn[tr], alpha = 0.5, nfolds = 5); m_en0 <- mae(as.numeric(predict(e0, Xte, s = e0$lambda.min)), yn[te])
  sel_key <- paste(pmin(tp$a, tp$b), pmax(tp$a, tp$b))
  rand_mae <- mean(replicate(5, { repeat { ab <- sample(S, 2); k <- paste(min(ab), max(ab)); if (!k %in% sel_key) break }
    P <- do.call(rbind, lapply(seq_len(K), function(i) { repeat { ab <- sample(S, 2); k <- paste(min(ab), max(ab)); if (!k %in% sel_key) break }; data.frame(a = ab[1], b = ab[2]) }))
    en_mae(P) }))
  data.frame(fold = nm, inc_drop_pair_cpgs = inc_pair, inc_drop_matched_cpgs = inc_match,
             en_gain_selected_pairs = m_en0 - en_mae(tp[, c("a", "b")]), en_gain_random_repairings = m_en0 - rand_mae)
}))
cat("\n== PART 2: matched ablation (MAE change in years; mean over folds, SD of the paired difference) ==\n")
d1 <- res2$inc_drop_pair_cpgs - res2$inc_drop_matched_cpgs; d2 <- res2$en_gain_selected_pairs - res2$en_gain_random_repairings
cat(sprintf("XGBoost: dropping pair CpGs +%.3f | dropping importance-matched non-pair CpGs +%.3f | difference %.3f (SD %.3f)\n",
            mean(res2$inc_drop_pair_cpgs), mean(res2$inc_drop_matched_cpgs), mean(d1), sd(d1)))
cat(sprintf("Elastic Net gain: selected pairs %.3f | random re-pairings of same CpGs %.3f | difference %.3f (SD %.3f)\n",
            mean(res2$en_gain_selected_pairs), mean(res2$en_gain_random_repairings), mean(d2), sd(d2)))
cat("A difference near zero (relative to its SD) means the 'interaction' CpGs/terms are no more useful than comparable controls.\n")
saveRDS(list(part1 = part1, res2 = res2), "controls_05b.rds"); write.csv(res2, "controls_05b_folds.csv", row.names = FALSE); write.csv(part1, "controls_05b_part1.csv")
