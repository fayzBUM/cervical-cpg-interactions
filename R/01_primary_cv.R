# 01_primary_cv.R -- PRIMARY analysis on the 197 normal samples, plus the 200-sample sensitivity check.
# No batch correction; no age used anywhere outside the training folds.
source("00_common.R")   # run from the folder that holds the scripts and data files
res215 <- run_cv(Mn, yn, bn)
res200 <- run_cv(Mn[, k200], yn[k200], bn[k200])
cat("\n== 197 normal samples (uncorrected) ==\n");   print(summ(res215))
cat("\n== 182 normal samples (without GSE30759) (uncorrected) ==\n");   print(summ(res200))
cat("\nFolds are not independent: report means and SDs, not p-values.\n")
saveRDS(list(res215 = res215, res200 = res200), "primary_cv_215.rds")
write.csv(rbind(cbind(set = "215", summ(res215)), cbind(set = "200", summ(res200))), "primary_cv_215_summary.csv")
