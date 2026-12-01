# 15_corrected_ci.R -- 95% confidence intervals for model differences, corrected for overlapping CV folds.
# Repeated k-fold folds share training samples, so a plain t-test is too optimistic. We use the corrected resampled
# t-test (Nadeau & Bengio, 2003; Bouckaert & Frank, 2004): variance multiplied by (1/J + n_test/n_train), df = J - 1.
# Reads saved fold-level results only; no models are refitted. Runs in seconds.
# run from the folder with the data files and scripts

corrected_ci <- function(d, k = 5, label = "") {
  d <- d[!is.na(d)]; J <- length(d); ratio <- 1 / (k - 1)            # n_test / n_train for k-fold CV
  m <- mean(d); se <- sqrt((1 / J + ratio) * var(d)); tq <- qt(0.975, J - 1)
  p <- 2 * pt(-abs(m / se), J - 1)
  data.frame(comparison = label, folds = J, mean_diff = round(m, 3), ci_low = round(m - tq * se, 3),
             ci_high = round(m + tq * se, 3), p_corrected = signif(p, 2))
}
pair <- function(res, a, b) {                                         # positive = model b more accurate than a
  wa <- res[res$model == a, c("fold", "mae")]; wb <- res[res$model == b, c("fold", "mae")]
  m <- merge(wa, wb, by = "fold"); m$mae.x - m$mae.y
}

out <- list()
## 1. six models, 197 normal samples, no correction (25 folds)
sm <- readRDS("six_models_215.rds")$none
for (pr in list(c("ElasticNet", "XGBoost"), c("ElasticNet", "LightGBM"), c("LASSO", "XGBoost"), c("LASSO", "LightGBM"),
                c("ElasticNet", "LASSO"), c("Ridge", "ElasticNet"), c("RandomForest", "ElasticNet")))
  out[[length(out) + 1]] <- corrected_ci(pair(sm, pr[1], pr[2]), label = paste("197 normal:", pr[1], "minus", pr[2]))
# best linear family vs best non-linear family per fold
w <- reshape(sm[, c("fold", "model", "mae")], idvar = "fold", timevar = "model", direction = "wide")
out[[length(out) + 1]] <- corrected_ci(pmin(w$mae.ElasticNet, w$mae.LASSO, w$mae.Ridge) -
                                       pmin(w$mae.XGBoost, w$mae.LightGBM, w$mae.RandomForest),
                                       label = "197 normal: best linear minus best non-linear (per fold)")

## 2. primary analysis files (197 and 182 samples)
pc <- readRDS("primary_cv_215.rds")
out[[length(out) + 1]] <- corrected_ci(pc$res215$en - pc$res215$xgb, label = "Primary 197: Elastic Net minus XGBoost")
out[[length(out) + 1]] <- corrected_ci(pc$res215$mean_only - pc$res215$en, label = "Primary 197: mean-only minus Elastic Net")
out[[length(out) + 1]] <- corrected_ci(pc$res215$dataset_only - pc$res215$en, label = "Primary 197: dataset-only minus Elastic Net")
out[[length(out) + 1]] <- corrected_ci(pc$res200$en - pc$res200$xgb, label = "182 (no GSE30759): Elastic Net minus XGBoost")

## 3. blood and tumour (07b)
if (file.exists("blood_tumour_models_07b.rds")) {
  bt7 <- readRDS("blood_tumour_models_07b.rds")
  out[[length(out) + 1]] <- corrected_ci(bt7$blood$en - bt7$blood$xgb, label = "Blood 656: Elastic Net minus XGBoost")
  out[[length(out) + 1]] <- corrected_ci(bt7$tumour$en - bt7$tumour$xgb, label = "Tumour 312: Elastic Net minus XGBoost")
}

tab <- do.call(rbind, out)
cat("\n== Corrected 95% confidence intervals (MAE difference in years; positive = second model more accurate) ==\n")
print(tab, row.names = FALSE)
cat("\nRead: an interval that includes 0 means no detectable difference. The width shows the largest difference the data",
    "cannot rule out, e.g. 'the XGBoost advantage is at most X years'.\n")
write.csv(tab, "corrected_ci_15.csv", row.names = FALSE)
