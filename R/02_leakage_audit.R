# 02_leakage_audit.R -- the leakage & confounding audit (thesis section). Same CV, different data handling.
source("00_common.R")   # run from the folder that holds the scripts and data files
ids <- colnames(Mn)

# A. uncorrected (primary)
A <- run_cv(Mn, yn, bn)
# B. ComBat, batch only, fitted on all 197 BEFORE CV (batch correction may remove real age signal)
B <- run_cv(ComBat(dat = Mn, batch = bn), yn, bn)
# C. ComBat with age as covariate, fitted on all 197 BEFORE CV (the LEAK -- for demonstration only)
C <- run_cv(ComBat(dat = Mn, batch = bn, mod = model.matrix(~ yn)), yn, bn)
# D. cancer samples included in training (263), uncorrected; scored on ALL 263 and on the normal samples only
set.seed(42)
trl <- createMultiFolds(y_all, k = 5, times = 5)
D <- do.call(rbind, lapply(names(trl), function(nm) {
  tr <- trl[[nm]]; te <- setdiff(seq_along(y_all), tr); ten <- te[!is_cancer[te]]
  cp <- select_top(M2[, tr], y_all[tr]); Xtr <- t(M2[cp, tr])
  en <- fit_en(Xtr, y_all[tr]); xg <- fit_xgb(Xtr, y_all[tr])
  f <- function(idx) { Xte <- t(M2[cp, idx])
    c(en = mae(as.numeric(predict(en, Xte, s = en$lambda.min)), y_all[idx]),
      xgb = mae(predict(xg, xgb.DMatrix(Xte)), y_all[idx])) }
  a <- f(te); n <- f(ten)
  data.frame(fold = nm, en_all = a["en"], xgb_all = a["xgb"], en_normal = n["en"], xgb_normal = n["xgb"])
}))
audit <- data.frame(
  scenario = c("A uncorrected (primary)", "B batch-only ComBat before CV", "C age-in-ComBat before CV (LEAK)"),
  mean_only = sapply(list(A, B, C), function(d) mean(d$mean_only)),
  dataset_only = sapply(list(A, B, C), function(d) mean(d$dataset_only)),
  en = sapply(list(A, B, C), function(d) mean(d$en)),
  xgb = sapply(list(A, B, C), function(d) mean(d$xgb)))
audit[, -1] <- round(audit[, -1], 3)
cat("\n== Leakage / confounding audit (MAE, years; 197 normal samples) ==\n"); print(audit)
cat("\n== Cancer in training (263 samples), EN vs XGB, scored on all vs normal-only ==\n")
print(round(colMeans(D[, -1]), 3))
saveRDS(list(A = A, B = B, C = C, D = D), "audit_215.rds"); write.csv(audit, "audit_215_table.csv", row.names = FALSE)
