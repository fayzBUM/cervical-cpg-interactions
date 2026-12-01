# 10b_oracle_checks.R -- WHY did the positive control (10) fail to find planted interactions?
# Uses the same planted pairs as 10 (positive_control_10.rds). Planted CpGs are forced into the feature set here.
#  1. Oracle Elastic Net: add the TRUE planted products as features. Big gain = signal is learnable (failure is in discovery).
#  2. XGBoost on ONLY the 6 planted CpGs: does SHAP rank the planted pairs top-3 of 15? (chance = 0.2 per pair)
#  3. Deeper XGBoost (depth 6, 600 rounds) on all CpGs: does more flexibility recover planted pairs in the top 10?
source("00_common.R")   # run from the folder that holds the scripts and data files
pc <- readRDS("positive_control_10.rds"); plantA <- pc$plantA; plantB <- pc$plantB

top_pairs_fold <- function(model, Xtr, K = 10) {
  pp <- ncol(Xtr); arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:pp, 1:pp, drop = FALSE]), c(2, 3), mean)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
make_y <- function(P, s) {
  if (s == 0) return(yn)
  term <- rowSums(sapply(seq_len(nrow(P)), function(k) as.numeric(scale(Mn[P[k, 1], ]) * scale(Mn[P[k, 2], ]))))
  yn + (term - mean(term)) / sd(term) * s
}
prods <- function(X, P) { M <- sapply(seq_len(nrow(P)), function(k) X[, P[k, 1]] * X[, P[k, 2]]); colnames(M) <- paste0("planted", seq_len(nrow(P))); M }
deep_params <- modifyList(xgb_params, list(max_depth = 6))
set.seed(42); folds <- createFolds(yn, k = 5)

run_oracle <- function(y, P) {
  pk <- key(P[, 1], P[, 2]); pv <- as.vector(P)
  do.call(rbind, lapply(seq_along(folds), function(f) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    cpP <- union(select_top(Mn[, tr], y[tr]), pv)
    Xtr <- t(Mn[cpP, tr]); Xte <- t(Mn[cpP, te])
    en0 <- fit_en(Xtr, y[tr]); m0 <- mae(as.numeric(predict(en0, Xte, s = en0$lambda.min)), y[te])
    en1 <- fit_en(cbind(Xtr, prods(Xtr, P)), y[tr]); m1 <- mae(as.numeric(predict(en1, cbind(Xte, prods(Xte, P)), s = en1$lambda.min)), y[te])
    Xp_tr <- Xtr[, pv]; Xp_te <- Xte[, pv]
    enp <- fit_en(Xp_tr, y[tr]); m_enp <- mae(as.numeric(predict(enp, Xp_te, s = enp$lambda.min)), y[te])
    xp <- fit_xgb(Xp_tr, y[tr]); m_xp <- mae(predict(xp, xgb.DMatrix(Xp_te)), y[te])
    tpp <- top_pairs_fold(xp, Xp_tr, 3)
    xd <- xgb.train(params = deep_params, data = xgb.DMatrix(Xtr, label = y[tr]), nrounds = 600, verbose = 0)
    m_xd <- mae(predict(xd, xgb.DMatrix(Xte)), y[te]); tpd <- top_pairs_fold(xd, Xtr, 10)
    data.frame(en_plain = m0, en_with_true_products = m1, en_planted_only = m_enp, xgb_planted_only = m_xp,
               recovered_planted_only = mean(pk %in% key(tpp$a, tpp$b)), xgb_deep = m_xd,
               recovered_deep = mean(pk %in% key(tpd$a, tpd$b)))
  }))
}
out <- list()
for (sc in c("A", "B")) for (s in c(0, 3, 5)) {
  P <- if (sc == "A") plantA else plantB
  r <- run_oracle(make_y(P, s), P)
  out[[paste(sc, s)]] <- data.frame(scenario = sc, effect_sd_years = s, t(round(colMeans(r), 3)),
                                    oracle_gain = round(mean(r$en_plain - r$en_with_true_products), 3))
  cat("scenario", sc, "size", s, "done\n")
}
tab <- do.call(rbind, out); rownames(tab) <- NULL
cat("\n== ORACLE CHECKS (MAE in years; 5 folds) ==\n"); print(tab, row.names = FALSE)
cat("\nRead: oracle_gain > 0 at s = 3/5 means the planted signal is learnable.",
    "recovered_planted_only near 1 means SHAP finds pairs when the search is small (chance about 0.2).",
    "recovered_deep shows whether a more flexible model finds them among all CpGs.\n")
saveRDS(tab, "oracle_checks_10b.rds"); write.csv(tab, "oracle_checks_10b.csv", row.names = FALSE)
