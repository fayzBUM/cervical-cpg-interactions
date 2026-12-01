# 02b_leak_decomposition.R -- separate the two possible leaks:
#   (1) batch correction fitted on all samples before CV (with or without age)
#   (2) the 300 CpGs chosen with limma on ALL samples before CV (feature-selection leak)
# Needs audit_215.rds from 02_leakage_audit.R (selection-inside results).
source("00_common.R")   # run from the folder that holds the scripts and data files

run_cv_fixed <- function(Mx, y, b, cp, times = 5, seed = 42) {   # CpG set fixed in advance
  set.seed(seed); trl <- createMultiFolds(y, k = 5, times = times)
  do.call(rbind, lapply(names(trl), function(nm) {
    tr <- trl[[nm]]; te <- setdiff(seq_along(y), tr)
    Xtr <- t(Mx[cp, tr]); Xte <- t(Mx[cp, te])
    en <- fit_en(Xtr, y[tr]); pe <- as.numeric(predict(en, Xte, s = en$lambda.min))
    px <- predict(fit_xgb(Xtr, y[tr]), xgb.DMatrix(Xte))
    data.frame(fold = nm, en = mae(pe, y[te]), xgb = mae(px, y[te]))
  }))
}
mats <- list(
  none       = Mn,
  batch_only = ComBat(dat = Mn, batch = bn),
  age_combat = ComBat(dat = Mn, batch = bn, mod = model.matrix(~ yn)))
outside <- lapply(mats, function(Mx) { cp <- select_top(Mx, yn); run_cv_fixed(Mx, yn, bn, cp) })
a <- readRDS("audit_215.rds"); inside <- list(none = a$A, batch_only = a$B, age_combat = a$C)

tab <- do.call(rbind, lapply(names(mats), function(k) data.frame(
  correction = k,
  EN_sel_inside = mean(inside[[k]]$en),  XGB_sel_inside = mean(inside[[k]]$xgb),
  EN_sel_outside = mean(outside[[k]]$en), XGB_sel_outside = mean(outside[[k]]$xgb))))
tab[, -1] <- round(tab[, -1], 3)
cat("\n== MAE (years), 197 normal samples. 'sel_outside' = limma on all samples before CV (leaky) ==\n"); print(tab, row.names = FALSE)
cat("\nSelection-leak effect (inside minus outside), per correction:\n")
print(round(data.frame(correction = tab$correction, EN = tab$EN_sel_inside - tab$EN_sel_outside,
                       XGB = tab$XGB_sel_inside - tab$XGB_sel_outside)[, -1], 3))

# ---- optional: try to reproduce the ORIGINAL pipeline (age-ComBat on all 263 incl. cancer, pre-selected CpGs) ----
try({
  mm <- mc[[which(sapply(mc, is.matrix))[1]]]
  sel <- readRDS("top_cpgs_selected.rds"); sel <- as.character(unlist(sel))
  ok  <- intersect(colnames(mm), colnames(Mn)); sel <- intersect(sel, rownames(mm))
  yy  <- yn[match(ok, colnames(Mn))]; bb <- bn[match(ok, colnames(Mn))]
  orig <- run_cv_fixed(mm[, ok], yy, bb, sel)
  cat("\n== Original pipeline reproduced on the 197 normal samples (age-ComBat on 263, CpGs pre-selected) ==\n")
  cat("EN:", round(mean(orig$en), 3), " XGB:", round(mean(orig$xgb), 3), " (CpGs used:", length(sel), ")\n")
}, silent = FALSE)
saveRDS(list(tab = tab, outside = outside), "leak_decomposition_215.rds"); write.csv(tab, "leak_decomposition_215.csv", row.names = FALSE)
