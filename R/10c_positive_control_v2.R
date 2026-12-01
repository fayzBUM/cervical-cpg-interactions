# 10c_positive_control_v2.R -- CORRECTED positive control.
# Script 10 planted products of standardised beta values; for skewed, near-constant CpGs this puts most of the effect on a
# few samples, so the 'interaction' was mostly outlier ages (the oracle check in 10b showed it was not learnable).
# Fixes: (1) planted CpGs must have above-median variability; (2) each CpG converted to normal scores (rank-based) before
# building the effect; (3) two forms: multiplicative and threshold (effect only when BOTH CpGs are high); (4) diagnostics and
# an oracle check (Elastic Net given the true planted effect) so an invalid simulation is visible.
source("00_common.R")   # run from the folder that holds the scripts and data files

top_pairs_fold <- function(model, Xtr, K = 10) {
  pp <- ncol(Xtr); arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:pp, 1:pp, drop = FALSE]), c(2, 3), mean)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
key <- function(a, b) paste(pmin(a, b), pmax(a, b))
conc <- function(t) { t <- (t - mean(t)) / sd(t); c(max_abs_z = round(max(abs(t)), 1), share_of_variance_in_top5_samples = round(sum(sort(t^2, decreasing = TRUE)[1:5]) / sum(t^2), 3)) }

## ---- diagnostic for the ORIGINAL simulation (script 10) ----
old <- readRDS("positive_control_10.rds")
old_term <- function(P) rowSums(sapply(seq_len(nrow(P)), function(k) as.numeric(scale(Mn[P[k, 1], ]) * scale(Mn[P[k, 2], ]))))
cat("Original simulation, how concentrated the planted effect was (a well-spread effect gives max |z| ~3 and top-5 share ~0.1):\n")
print(rbind(A = conc(old_term(old$plantA)), B = conc(old_term(old$plantB))))

## ---- new planted CpGs ----
nscore <- function(v) qnorm((rank(v, ties.method = "average") - 0.5) / length(v))
sdv <- apply(Mn, 1, sd); varok <- names(sdv)[sdv > median(sdv)]
rk <- rownames(topTable(eBayes(lmFit(Mn, model.matrix(~ yn))), coef = 2, number = Inf, sort.by = "p"))
rkv <- rk[rk %in% varok]
set.seed(11)
plantA <- matrix(sample(rkv[11:100], 6), ncol = 2, byrow = TRUE)          # variable CpGs with age effects
plantB <- matrix(sample(tail(rkv, 3000), 6), ncol = 2, byrow = TRUE)      # variable CpGs without age association
cat("\nScenario A pairs:\n"); print(plantA); cat("Scenario B pairs:\n"); print(plantB)

planted_term <- function(P, form) {
  t <- rowSums(sapply(seq_len(nrow(P)), function(k) {
    a <- nscore(Mn[P[k, 1], ]); b <- nscore(Mn[P[k, 2], ])
    if (form == "product") a * b else as.numeric(a > 0 & b > 0) }))
  (t - mean(t)) / sd(t)
}
cat("\nNew simulation, concentration of the planted effect:\n")
print(rbind(A_product = conc(planted_term(plantA, "product")), A_threshold = conc(planted_term(plantA, "threshold")),
            B_product = conc(planted_term(plantB, "product")), B_threshold = conc(planted_term(plantB, "threshold"))))

set.seed(42); folds <- createFolds(yn, k = 5)
run_sim <- function(P, form, s) {
  term <- planted_term(P, form); y <- yn + s * term; pk <- key(P[, 1], P[, 2])
  do.call(rbind, lapply(seq_along(folds), function(f) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    cp <- select_top(Mn[, tr], y[tr]); Xtr <- t(Mn[cp, tr]); Xte <- t(Mn[cp, te])
    en <- fit_en(Xtr, y[tr]); m_en <- mae(as.numeric(predict(en, Xte, s = en$lambda.min)), y[te])
    eo <- fit_en(cbind(Xtr, oracle = term[tr]), y[tr]); m_or <- mae(as.numeric(predict(eo, cbind(Xte, oracle = term[te]), s = eo$lambda.min)), y[te])
    xg <- fit_xgb(Xtr, y[tr]); m_xg <- mae(predict(xg, xgb.DMatrix(Xte)), y[te])
    tp <- top_pairs_fold(xg, Xtr, 10)
    pm <- function(X) { M <- sapply(seq_len(nrow(tp)), function(i) X[, tp$a[i]] * X[, tp$b[i]]); colnames(M) <- paste0("int", seq_len(nrow(tp))); M }
    e1 <- fit_en(cbind(Xtr, pm(Xtr)), y[tr]); m_en1 <- mae(as.numeric(predict(e1, cbind(Xte, pm(Xte)), s = e1$lambda.min)), y[te])
    data.frame(en = m_en, xgb = m_xg, oracle = m_or, en_top_pairs = m_en1,
               selected = mean(as.vector(P) %in% cp), recovered = mean(pk %in% key(tp$a, tp$b)))
  }))
}
out <- list()
for (sc in c("A", "B")) for (form in c("product", "threshold")) for (s in c(0, 3, 5)) {
  if (s == 0 && form == "threshold") next
  P <- if (sc == "A") plantA else plantB
  r <- run_sim(P, form, s)
  out[[paste(sc, form, s)]] <- data.frame(scenario = sc, form = ifelse(s == 0, "none", form), effect_sd_years = s,
    EN = mean(r$en), XGB = mean(r$xgb), EN_minus_XGB = mean(r$en - r$xgb), gap_sd = sd(r$en - r$xgb),
    oracle_gain = mean(r$en - r$oracle), EN_gain_top_pairs = mean(r$en - r$en_top_pairs),
    planted_selected = mean(r$selected), planted_recovered = mean(r$recovered))
  cat("scenario", sc, form, "size", s, "done\n")
}
tab <- do.call(rbind, out); rownames(tab) <- NULL; tab[, 4:11] <- round(tab[, 4:11], 3)
cat("\n== CORRECTED POSITIVE CONTROL (MAE in years; 5 folds) ==\n"); print(tab, row.names = FALSE)
cat("\nValidity check: oracle_gain should be clearly > 0 at sizes 3 and 5. If it is near 0, the simulated effect is not learnable and the row should not be interpreted.\n")
saveRDS(list(tab = tab, plantA = plantA, plantB = plantB), "positive_control_10c.rds"); write.csv(tab, "positive_control_10c.csv", row.names = FALSE)
