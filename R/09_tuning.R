# 09_tuning.R -- hyperparameter tuning inside nested CV (removes the 'fixed, untuned' limitation).
# Outer: 5-fold x 2 repeats (10 folds). Inner: 5-fold CV random search on the outer-training data only (10 configs each for
# XGBoost and LightGBM; alpha grid for Elastic Net). The outer test fold is never used for tuning. SLOW.
source("00_common.R")   # run from the folder that holds the scripts and data files
suppressPackageStartupMessages(library(lightgbm))

tune_xgb <- function(Xtr, ytr, ntry = 10) {
  best <- list(score = Inf); dtr <- xgb.DMatrix(Xtr, label = ytr); fl <- createFolds(ytr, k = 5)
  for (i in 1:ntry) {
    pr <- list(objective = "reg:squarederror", eval_metric = "mae", max_depth = sample(2:5, 1), eta = runif(1, 0.02, 0.1),
               subsample = runif(1, 0.6, 1), colsample_bytree = runif(1, 0.4, 1), min_child_weight = sample(1:8, 1), lambda = 10^runif(1, -1, 1.5))
    cv <- xgb.cv(params = pr, data = dtr, nrounds = 500, folds = fl, early_stopping_rounds = 20, verbose = 0)
    el <- cv$evaluation_log; j <- which.min(el$test_mae_mean)
    if (el$test_mae_mean[j] < best$score) best <- list(score = el$test_mae_mean[j], params = pr, nrounds = j)
  }
  best }
tune_lgb <- function(Xtr, ytr, ntry = 10) {
  best <- list(score = Inf)
  for (i in 1:ntry) {
    pr <- list(objective = "regression", metric = "l1", learning_rate = runif(1, 0.02, 0.1), num_leaves = sample(4:16, 1), min_data_in_leaf = sample(3:15, 1),
               feature_fraction = runif(1, 0.4, 1), bagging_fraction = runif(1, 0.6, 1), bagging_freq = 1, lambda_l2 = 10^runif(1, -1, 1.5), verbose = -1)
    cv <- lgb.cv(params = pr, data = lgb.Dataset(Xtr, label = ytr), nrounds = 500, nfold = 5, early_stopping_rounds = 20, verbose = -1)
    if (cv$best_score < best$score) best <- list(score = cv$best_score, params = pr, nrounds = cv$best_iter)
  }
  best }
tune_en <- function(Xtr, ytr) {
  fid <- sample(rep(1:5, length.out = nrow(Xtr))); best <- list(score = Inf)
  for (a in c(0, 0.25, 0.5, 0.75, 1)) { f <- cv.glmnet(Xtr, ytr, alpha = a, foldid = fid); s <- min(f$cvm); if (s < best$score) best <- list(score = s, fit = f) }
  best }
lgb_default <- list(objective = "regression", learning_rate = 0.05, num_leaves = 8, min_data_in_leaf = 5, feature_fraction = 0.8,
                    bagging_fraction = 0.8, bagging_freq = 1, verbose = -1)
set.seed(42); trl <- createMultiFolds(yn, k = 5, times = 2)
res <- do.call(rbind, lapply(names(trl), function(nm) {
  tr <- trl[[nm]]; te <- setdiff(seq_along(yn), tr)
  cpf <- select_top(Mn[, tr], yn[tr]); Xtr <- t(Mn[cpf, tr]); Xte <- t(Mn[cpf, te])
  en0 <- fit_en(Xtr, yn[tr]); m_en0 <- mae(as.numeric(predict(en0, Xte, s = en0$lambda.min)), yn[te])
  te1 <- tune_en(Xtr, yn[tr]); m_en1 <- mae(as.numeric(predict(te1$fit, Xte, s = te1$fit$lambda.min)), yn[te])
  m_x0 <- mae(predict(fit_xgb(Xtr, yn[tr]), xgb.DMatrix(Xte)), yn[te])
  tx <- tune_xgb(Xtr, yn[tr]); m_x1 <- mae(predict(xgb.train(params = tx$params, data = xgb.DMatrix(Xtr, label = yn[tr]), nrounds = tx$nrounds, verbose = 0), xgb.DMatrix(Xte)), yn[te])
  m_l0 <- mae(predict(lgb.train(params = lgb_default, data = lgb.Dataset(Xtr, label = yn[tr]), nrounds = 200, verbose = -1), Xte), yn[te])
  tl <- tune_lgb(Xtr, yn[tr]); m_l1 <- mae(predict(lgb.train(params = tl$params, data = lgb.Dataset(Xtr, label = yn[tr]), nrounds = tl$nrounds, verbose = -1), Xte), yn[te])
  cat(nm, "done\n")
  data.frame(fold = nm, en_untuned = m_en0, en_tuned = m_en1, xgb_untuned = m_x0, xgb_tuned = m_x1, lgb_untuned = m_l0, lgb_tuned = m_l1)
}))
tab <- data.frame(model = c("Elastic Net", "XGBoost", "LightGBM"),
                  untuned = c(mean(res$en_untuned), mean(res$xgb_untuned), mean(res$lgb_untuned)),
                  tuned = c(mean(res$en_tuned), mean(res$xgb_tuned), mean(res$lgb_tuned)),
                  tuned_sd = c(sd(res$en_tuned), sd(res$xgb_tuned), sd(res$lgb_tuned)))
tab[, -1] <- round(tab[, -1], 3); cat("\n== Nested-CV tuning (MAE, years; 10 outer folds) ==\n"); print(tab, row.names = FALSE)
d <- res$en_tuned - res$xgb_tuned
cat(sprintf("Tuned Elastic Net minus tuned XGBoost: %.3f (SD %.3f)\n", mean(d), sd(d)))
d2 <- res$en_tuned - res$lgb_tuned; cat(sprintf("Tuned Elastic Net minus tuned LightGBM: %.3f (SD %.3f)\n", mean(d2), sd(d2)))
saveRDS(res, "tuning_09.rds"); write.csv(tab, "tuning_09_summary.csv", row.names = FALSE)
