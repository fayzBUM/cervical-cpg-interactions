# 07_blood_tumour_interactions.R -- do interaction patterns differ between cervical, blood and tumour data?
# Design: same CpGs (the cervical-selected set present in all three), same model, equal-size subsets (100 vs 100),
# 5 repeats. Compare WITHIN-dataset reproducibility (two disjoint subsets of one dataset) with ACROSS-dataset similarity.
# If across ~ within, no structural difference is detectable; if across < within, patterns differ beyond sampling noise.
source("00_common.R")   # run from the folder that holds the scripts and data files

cp <- select_top(Mn, yn)                                   # cervical candidate CpGs (limma on all 215; descriptive)
load_ext <- function(f) {
  o <- readRDS(f); b <- o$beta; a <- if (!is.null(o$age)) o$age else o$ages
  if (is.null(b) || is.null(a)) { str(o, max.level = 1); stop(paste("Cannot find beta and age in", f, "- check the names printed above")) }
  b <- as.matrix(b); a <- as.numeric(a)
  if (ncol(b) != length(a) && nrow(b) == length(a)) b <- t(b)
  stopifnot(ncol(b) == length(a)); ok <- !is.na(a); list(b = b[, ok], a = a[ok])
}
blood <- load_ext("gse40279_27k_overlap.rds"); tum <- load_ext("tcga_27k_overlap.rds")
common <- Reduce(intersect, list(cp, rownames(blood$b), rownames(tum$b)))
cat("CpGs shared by cervical-selected set, blood and tumour data:", length(common), "of", length(cp), "\n")
cat("Samples: cervical", ncol(Mn), "| blood", ncol(blood$b), "| tumour", ncol(tum$b), "\n")
stopifnot(length(common) >= 100)
prep <- function(X) { X <- X[common, , drop = FALSE]; if (anyNA(X)) X <- impute.knn(X)$data; X }
D <- list(cervical = list(X = prep(Mn), y = yn), blood = list(X = prep(blood$b), y = blood$a), tumour = list(X = prep(tum$b), y = tum$a))
p <- length(common); npairs <- choose(p, 2); msz <- min(100, floor(min(sapply(D, function(d) length(d$y))) / 2))
cat("Subset size per comparison:", msz, "\n")
stopifnot(all(sapply(D, function(d) length(d$y)) >= 2 * msz))

int_matrix <- function(X, y) {
  Xs <- t(X); mod <- fit_xgb(Xs, y); arr <- predict(mod, xgb.DMatrix(Xs), predinteraction = TRUE)[, 1:p, 1:p]
  m <- apply(abs(arr), c(2, 3), mean); dimnames(m) <- list(common, common); m }
ut <- upper.tri(matrix(0, p, p)); ij <- which(ut, arr.ind = TRUE)
resid_vec <- function(m) { d <- diag(m); v <- m[ut]; e <- log(d[ij[, 1]] * d[ij[, 2]] + 1e-8); residuals(lm(log(v + 1e-8) ~ e)) }
topset <- function(m, k = 50) order(-m[ut])[1:k]
compare <- function(m1, m2) c(raw = cor(m1[ut], m2[ut], method = "spearman"), resid = cor(resid_vec(m1), resid_vec(m2), method = "spearman"),
                              main = cor(diag(m1), diag(m2), method = "spearman"), top50 = length(intersect(topset(m1), topset(m2))))
set.seed(42); R <- 5; out <- list()
for (r in 1:R) {
  M <- lapply(D, function(d) { idx <- sample(length(d$y), 2 * msz); list(a = int_matrix(d$X[, idx[1:msz]], d$y[idx[1:msz]]),
                                                                       b = int_matrix(d$X[, idx[(msz + 1):(2 * msz)]], d$y[idx[(msz + 1):(2 * msz)]])) })
  out[[r]] <- rbind(
    "within cervical" = compare(M$cervical$a, M$cervical$b), "within blood" = compare(M$blood$a, M$blood$b), "within tumour" = compare(M$tumour$a, M$tumour$b),
    "cervical vs blood" = compare(M$cervical$a, M$blood$a), "cervical vs tumour" = compare(M$cervical$a, M$tumour$a), "blood vs tumour" = compare(M$blood$a, M$tumour$a))
  cat("repeat", r, "done\n")
}
arr3 <- simplify2array(out); mean_t <- apply(arr3, c(1, 2), mean); sd_t <- apply(arr3, c(1, 2), sd)
tab <- data.frame(comparison = rownames(mean_t), spearman_raw = round(mean_t[, "raw"], 3), spearman_after_main_effects = round(mean_t[, "resid"], 3),
                  spearman_main_effects = round(mean_t[, "main"], 3), top50_pairs_shared = round(mean_t[, "top50"], 1),
                  top50_expected_by_chance = round(50 * 50 / npairs, 2), sd_raw = round(sd_t[, "raw"], 3))
cat("\n== Interaction-pattern similarity (", msz, "samples per subset;", R, "repeats; mean over repeats) ==\n"); print(tab, row.names = FALSE)
cat("Read: compare each 'vs' row with the 'within' rows. Similar values = no detectable difference between tissues at this sample size.\n")

# descriptive: full-data main-effect ranking in each dataset
topimp <- lapply(D, function(d) { Xs <- t(d$X); mod <- fit_xgb(Xs, d$y); ct <- predict(mod, xgb.DMatrix(Xs), predcontrib = TRUE)[, 1:p]; colnames(ct) <- common
  names(sort(colMeans(abs(ct)), decreasing = TRUE))[1:10] })
cat("\nTop-10 CpGs by importance in each dataset (full data):\n"); print(topimp)
cat("Shared top-10 CpGs: cervical-blood", length(intersect(topimp$cervical, topimp$blood)), "| cervical-tumour", length(intersect(topimp$cervical, topimp$tumour)),
    "| blood-tumour", length(intersect(topimp$blood, topimp$tumour)), "\n")
saveRDS(list(tab = tab, topimp = topimp), "blood_tumour_interactions_07.rds"); write.csv(tab, "blood_tumour_interactions_07.csv", row.names = FALSE)
