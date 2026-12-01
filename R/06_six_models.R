# 06_six_models.R -- six-model comparison on the 197 normal samples (same repeated 5-fold CV, limma inside folds).
# Models: Ridge, LASSO, Elastic Net (linear/additive) and Random Forest, LightGBM, XGBoost (non-linear).
# Hyperparameters are fixed, not tuned (say so in the thesis).
source("00_common.R")   # run from the folder that holds the scripts and data files
suppressPackageStartupMessages({ library(randomForest); library(lightgbm) })

fit_predict_all <- function(Xtr, ytr, Xte) {
  cvp <- function(a) { f <- cv.glmnet(Xtr, ytr, alpha = a, nfolds = 5); as.numeric(predict(f, Xte, s = f$lambda.min)) }
  rf  <- randomForest(Xtr, ytr, ntree = 500)
  lg  <- lgb.train(params = list(objective = "regression", learning_rate = 0.05, num_leaves = 8, min_data_in_leaf = 5,
                                 feature_fraction = 0.8, bagging_fraction = 0.8, bagging_freq = 1, verbose = -1),
                   data = lgb.Dataset(Xtr, label = ytr), nrounds = 200, verbose = -1)
  list(Ridge = cvp(0), LASSO = cvp(1), ElasticNet = cvp(0.5), RandomForest = as.numeric(predict(rf, Xte)),
       LightGBM = predict(lg, Xte), XGBoost = predict(fit_xgb(Xtr, ytr), xgb.DMatrix(Xte)))
}
run_six <- function(Mx, y, times = 5, seed = 42) {
  set.seed(seed); trl <- createMultiFolds(y, k = 5, times = times)
  do.call(rbind, lapply(names(trl), function(nm) {
    tr <- trl[[nm]]; te <- setdiff(seq_along(y), tr)
    cp <- select_top(Mx[, tr], y[tr]); P <- fit_predict_all(t(Mx[cp, tr]), y[tr], t(Mx[cp, te]))
    sst <- sum((y[te] - mean(y[tr]))^2)
    do.call(rbind, lapply(names(P), function(m)
      data.frame(fold = nm, model = m, mae = mae(P[[m]], y[te]), r2 = 1 - sum((y[te] - P[[m]])^2) / sst)))
  }))
}
report <- function(res, label) {
  mdl <- c("Ridge", "LASSO", "ElasticNet", "RandomForest", "LightGBM", "XGBoost")
  tab <- do.call(rbind, lapply(mdl, function(m) { d <- res[res$model == m, ]
    data.frame(model = m, type = ifelse(m %in% c("Ridge", "LASSO", "ElasticNet"), "linear", "non-linear"),
               mae_mean = mean(d$mae), mae_sd = sd(d$mae), r2_mean = mean(d$r2)) }))
  tab[, 3:5] <- round(tab[, 3:5], 3)
  cat("\n==", label, "(MAE in years; mean and SD over folds) ==\n"); print(tab, row.names = FALSE)
  lin <- res[res$model %in% mdl[1:3], ]; non <- res[res$model %in% mdl[4:6], ]
  cat("Linear-family mean MAE:", round(mean(lin$mae), 3), "| non-linear-family mean MAE:", round(mean(non$mae), 3), "\n")
  tab
}

# (1) PRIMARY: uncorrected
res_none <- run_six(Mn, yn); t_none <- report(res_none, "Six models, 197 normal, no batch correction")
# (2) SENSITIVITY: centre each CpG within its own dataset (label-free; also removes between-dataset age differences)
Mc <- Mn; for (b in unique(bn)) { i <- bn == b; Mc[, i] <- Mc[, i] - rowMeans(Mc[, i]) }
res_cen <- run_six(Mc, yn);  t_cen <- report(res_cen, "Six models, 197 normal, per-dataset centring")
cat("\nFolds are not independent: report means and SDs, not p-values. Hyperparameters were fixed, not tuned.\n")
saveRDS(list(none = res_none, centred = res_cen), "six_models_215.rds")
write.csv(rbind(cbind(setting = "none", t_none), cbind(setting = "centred", t_cen)), "six_models_215_summary.csv", row.names = FALSE)
