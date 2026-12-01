# 07b_blood_tumour_models.R -- age-prediction performance in BLOOD (GSE40279) and TUMOUR (TCGA-CESC) using ALL shared probes.
# limma picks the top 300 CpGs from ~24-25K probes INSIDE each training fold (replaces the old 264-CpG pool).
# Repeated 5-fold CV (3 repeats = 15 folds). Light on memory: does not load the cervical data.
# run from the folder with the data files and scripts
suppressPackageStartupMessages({ library(limma); library(glmnet); library(xgboost); library(caret) })
xgb_params <- list(objective = "reg:squarederror", max_depth = 3, eta = 0.05, subsample = 0.8, colsample_bytree = 0.8)
select_top <- function(X, y, n = 300) { fit <- eBayes(lmFit(X, model.matrix(~ y))); rownames(topTable(fit, coef = 2, number = n, sort.by = "p")) }
mae <- function(p, y) mean(abs(p - y))

cv_ext <- function(X, y, label, times = 3, seed = 42) {
  set.seed(seed); trl <- createMultiFolds(y, k = 5, times = times)
  res <- do.call(rbind, lapply(names(trl), function(nm) {
    tr <- trl[[nm]]; te <- setdiff(seq_along(y), tr)
    cpf <- select_top(X[, tr], y[tr]); Xtr <- t(X[cpf, tr]); Xte <- t(X[cpf, te])
    if (anyNA(Xtr) || anyNA(Xte)) {                       # fold-safe: fill gaps with TRAINING column means
      mu <- colMeans(Xtr, na.rm = TRUE)
      for (j in seq_len(ncol(Xtr))) { Xtr[is.na(Xtr[, j]), j] <- mu[j]; Xte[is.na(Xte[, j]), j] <- mu[j] } }
    en <- cv.glmnet(Xtr, y[tr], alpha = 0.5, nfolds = 5); pe <- as.numeric(predict(en, Xte, s = en$lambda.min))
    px <- predict(xgb.train(params = xgb_params, data = xgb.DMatrix(Xtr, label = y[tr]), nrounds = 200, verbose = 0), xgb.DMatrix(Xte))
    sst <- sum((y[te] - mean(y[tr]))^2)
    data.frame(fold = nm, mean_only = mae(mean(y[tr]), y[te]), en = mae(pe, y[te]), xgb = mae(px, y[te]),
               en_r2 = 1 - sum((y[te] - pe)^2) / sst, xgb_r2 = 1 - sum((y[te] - px)^2) / sst) }))
  d <- res$en - res$xgb
  cat(sprintf("\n== %s: %d samples, %d probes available, %d folds ==\n", label, length(y), nrow(X), nrow(res)))
  print(round(rbind(mean = colMeans(res[, -1]), sd = apply(res[, -1], 2, sd)), 3))
  cat(sprintf("Elastic Net minus XGBoost: %.3f years (SD %.3f)\n", mean(d), sd(d)))
  invisible(res)
}
blood <- readRDS("gse40279_27k_overlap.rds"); res_blood <- cv_ext(as.matrix(blood$beta), as.numeric(blood$age), "Blood GSE40279"); rm(blood); gc()
tum <- readRDS("tcga_27k_overlap.rds");      res_tum   <- cv_ext(as.matrix(tum$beta),   as.numeric(tum$age),   "Tumour TCGA-CESC"); rm(tum); gc()
cat("\nFolds are not independent: report means and SDs, not p-values.\n")
saveRDS(list(blood = res_blood, tumour = res_tum), "blood_tumour_models_07b.rds")
