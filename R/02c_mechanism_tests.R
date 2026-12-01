# 02c_mechanism_tests.R -- WHY did age-covariate ComBat on all 263 samples give XGBoost MAE ~1.8?
# Each scenario builds a corrected matrix on all 263 samples, then runs the SAME clean CV on the 197 normals
# (limma inside folds, 3 repeats of 5-fold). Only the correction changes between scenarios.
source("00_common.R")   # run from the folder that holds the scripts and data files
nidx <- which(!is_cancer)
yc <- as.numeric(is_cancer)

cvx <- function(Mfull, label) {
  Mx <- Mfull[, nidx]; set.seed(42); trl <- createMultiFolds(yn, k = 5, times = 3)
  ae_x <- matrix(NA_real_, length(yn), length(trl))
  f <- do.call(rbind, lapply(seq_along(trl), function(j) {
    tr <- trl[[j]]; te <- setdiff(seq_along(yn), tr)
    cp <- select_top(Mx[, tr], yn[tr]); Xtr <- t(Mx[cp, tr]); Xte <- t(Mx[cp, te])
    en <- fit_en(Xtr, yn[tr]); pe <- as.numeric(predict(en, Xte, s = en$lambda.min))
    px <- predict(fit_xgb(Xtr, yn[tr]), xgb.DMatrix(Xte))
    ae_x[te, j] <<- abs(px - yn[te])
    c(en = mae(pe, yn[te]), xgb = mae(px, yn[te]))
  }))
  ds <- tapply(rowMeans(ae_x, na.rm = TRUE), bn, mean)
  cat(sprintf("%-48s EN %.3f | XGB %.3f (SD %.3f)\n", label, mean(f[, "en"]), mean(f[, "xgb"]), sd(f[, "xgb"])))
  data.frame(scenario = label, EN = mean(f[, "en"]), XGB = mean(f[, "xgb"]), XGB_sd = sd(f[, "xgb"]),
             XGB_GSE30758 = ds["GSE30758"], XGB_GSE20080 = ds["GSE20080"], XGB_GSE30759n = ds["GSE30759"])
}
orig <- mc$beta[rownames(M2), colnames(M2)]
set.seed(1)
perm_all    <- sample(y_all)                                              # ages shuffled across ALL samples
perm_within <- ave(y_all, bt, FUN = function(v) v[sample.int(length(v))]) # ages shuffled within each dataset
noise       <- rnorm(ncol(M2))                                            # random covariate

res <- rbind(
  cvx(M2, "0 uncorrected"),
  cvx(orig, "1 original matrix (age-ComBat, all 263)"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ y_all)), "1b age-ComBat all 263, recomputed here"),
  cvx(ComBat(M2, bt), "2 batch-only ComBat, all 263"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ perm_all)), "3 'age' = shuffled across all samples"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ perm_within)), "4 'age' = shuffled within each dataset"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ y_all + yc)), "5 age + cancer status covariates"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ yc)), "6 cancer status covariate only"),
  cvx(ComBat(M2, bt, mod = model.matrix(~ noise)), "7 random noise covariate"))
rownames(res) <- NULL
cat("\n== Mechanism tests (MAE, years; 197 normals scored; XGB split by dataset) ==\n"); print(round(res[, -1], 3))
saveRDS(res, "mechanism_tests_215.rds"); write.csv(res, "mechanism_tests_215.csv", row.names = FALSE)
