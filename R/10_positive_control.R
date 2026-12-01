# 10_positive_control.R -- POSITIVE CONTROL: can our pipeline detect CpG-CpG interactions when they truly exist?
# We keep the real methylation data and real ages, and ADD a planted interaction effect of known size:
#     y_sim = real age + s * (standardised sum of 3 planted CpG x CpG products)
# Then we run the SAME pipeline (limma inside folds -> Elastic Net vs XGBoost -> SHAP top pairs -> EN + top-pair terms).
# Scenario A: planted CpGs already have age effects (they rank 11-100 for age association).
# Scenario B: planted CpGs have NO age association on their own (a 'pure' interaction).
# s = 0 is the real data (no planted effect). Takes a while (2 scenarios x 5 sizes x 5 folds).
source("00_common.R")   # run from the folder that holds the scripts and data files

top_pairs_fold <- function(model, Xtr, K = 10) {
  pp <- ncol(Xtr); arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:pp, 1:pp, drop = FALSE]), c(2, 3), mean)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
key <- function(a, b) paste(pmin(a, b), pmax(a, b))

set.seed(7)
rk <- rownames(topTable(eBayes(lmFit(Mn, model.matrix(~ yn))), coef = 2, number = Inf, sort.by = "p"))  # all CpGs ranked by age association
plantA <- matrix(sample(rk[11:100], 6), ncol = 2, byrow = TRUE)                       # CpGs with age effects
plantB <- matrix(sample(tail(rk, 5000), 6), ncol = 2, byrow = TRUE)                   # CpGs with no age association
cat("Scenario A planted pairs:\n"); print(plantA); cat("Scenario B planted pairs:\n"); print(plantB)
cat("Real age SD:", round(sd(yn), 2), "years\n")

make_y <- function(P, s) {
  if (s == 0) return(yn)
  term <- rowSums(sapply(seq_len(nrow(P)), function(k) as.numeric(scale(Mn[P[k, 1], ]) * scale(Mn[P[k, 2], ]))))
  yn + (term - mean(term)) / sd(term) * s
}
set.seed(42); folds <- createFolds(yn, k = 5)

run_sim <- function(y, P) {
  pk <- key(P[, 1], P[, 2])
  do.call(rbind, lapply(seq_along(folds), function(f) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    cp <- select_top(Mn[, tr], y[tr]); Xtr <- t(Mn[cp, tr]); Xte <- t(Mn[cp, te])
    en <- fit_en(Xtr, y[tr]); m_en <- mae(as.numeric(predict(en, Xte, s = en$lambda.min)), y[te])
    xg <- fit_xgb(Xtr, y[tr]); m_xg <- mae(predict(xg, xgb.DMatrix(Xte)), y[te])
    tp <- top_pairs_fold(xg, Xtr, 10)
    prod_mat <- function(X) { M <- sapply(seq_len(nrow(tp)), function(i) X[, tp$a[i]] * X[, tp$b[i]]); colnames(M) <- paste0("int", seq_len(nrow(tp))); M }
    e1 <- fit_en(cbind(Xtr, prod_mat(Xtr)), y[tr]); m_en1 <- mae(as.numeric(predict(e1, cbind(Xte, prod_mat(Xte)), s = e1$lambda.min)), y[te])
    data.frame(en = m_en, xgb = m_xg, en_plus_top_pairs = m_en1,
               planted_cpgs_selected = mean(as.vector(P) %in% cp),
               planted_pairs_in_top10 = mean(pk %in% key(tp$a, tp$b)))
  }))
}
sizes <- c(0, 1, 2, 3, 5)
res <- list()
for (sc in c("A", "B")) {
  P <- if (sc == "A") plantA else plantB
  for (s in sizes) {
    r <- run_sim(make_y(P, s), P)
    res[[paste(sc, s)]] <- data.frame(scenario = sc, effect_sd_years = s, share_of_variance = round(s^2 / (var(yn) + s^2), 3),
      EN = mean(r$en), XGB = mean(r$xgb), EN_minus_XGB = mean(r$en - r$xgb), gap_sd = sd(r$en - r$xgb),
      EN_gain_from_top_pairs = mean(r$en - r$en_plus_top_pairs),
      planted_cpgs_selected = mean(r$planted_cpgs_selected), planted_pairs_recovered = mean(r$planted_pairs_in_top10))
    cat("scenario", sc, "size", s, "done\n")
  }
}
tab <- do.call(rbind, res); rownames(tab) <- NULL; tab[, 4:10] <- round(tab[, 4:10], 3)
cat("\n== POSITIVE CONTROL (MAE in years; 5 folds) ==\n"); print(tab, row.names = FALSE)
cat("\nHow to read: as the planted effect grows, a working pipeline should show XGBoost pulling ahead (EN_minus_XGB > 0),",
    "planted pairs appearing in the SHAP top 10, and EN improving when top pairs are added.\n",
    "Compare those values with s = 0 (the real data). planted_cpgs_selected shows whether limma even kept the planted CpGs.\n")
saveRDS(list(tab = tab, plantA = plantA, plantB = plantB), "positive_control_10.rds"); write.csv(tab, "positive_control_10.csv", row.names = FALSE)
