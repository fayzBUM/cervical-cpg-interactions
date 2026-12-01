# 00_common.R -- load data, build the 197 normal-sample set, shared functions
# Run this first (source("00_common.R") is called by the other scripts).
data_dir <- getwd()   # run from the folder that holds the scripts and data files
setwd(data_dir)
suppressPackageStartupMessages({
  library(limma); library(glmnet); library(xgboost); library(caret)
  library(impute); library(sva); library(GEOquery)
})
set.seed(42)

l1 <- readRDS("GSE30758_clean.rds"); l2 <- readRDS("GSE20080_clean.rds"); l3 <- readRDS("GSE30759_clean.rds")
pr <- Reduce(intersect, list(rownames(l1$beta), rownames(l2$beta), rownames(l3$beta)))
M  <- as.matrix(cbind(l1$beta[pr,], l2$beta[pr,], l3$beta[pr,]))
bt <- c(rep("GSE30758", ncol(l1$beta)), rep("GSE20080", ncol(l2$beta)), rep("GSE30759", ncol(l3$beta)))

# ages (check the object names with str(mc) if this stops)
mc <- readRDS("merged_combat_clean.rds")
y_all <- if (!is.null(mc$ages)) mc$ages else mc$age
if (is.null(y_all)) stop("Cannot find ages in merged_combat_clean.rds; run str(mc, max.level=1)")
if (!is.null(names(y_all))) y_all <- y_all[colnames(M)]
stopifnot(length(y_all) == ncol(M), !anyNA(y_all))
y_all <- as.numeric(y_all)

# cancer labels from GEO metadata
# use a saved local copy of the metadata; download from GEO only if it is missing
if (file.exists("GSE30759_metadata.csv")) {
  meta <- read.csv("GSE30759_metadata.csv", row.names = 1, check.names = FALSE)
} else {
  options(timeout = 1200)
  meta <- pData(getGEO("GSE30759", GSEMatrix = TRUE)[[1]])
  write.csv(meta, "GSE30759_metadata.csv")
}
sc <- grep("(status|cancer|normal).*ch1$", colnames(meta), ignore.case = TRUE, value = TRUE)   # informational
cat("Metadata columns that may hold cancer status:", sc, "\n")
if (!length(sc)) { print(colnames(meta)); stop("No status column found; check the column names printed above.") }
cat("All sample-characteristic columns:\n"); print(grep("ch1$", colnames(meta), value = TRUE))
sc <- intersect(c("status(0=normal,1=cancer):ch1", "status.0.normal.1.cancer..ch1"), colnames(meta))[1]
if (is.na(sc)) { print(colnames(meta)); stop("Cancer status column not found; check the names printed above") }
cat("Using column:", sc, "; values:\n"); print(table(meta[[sc]]))
sv <- tolower(as.character(meta[[sc]]))
status <- setNames(as.numeric(grepl("^1$|cancer|tumou?r", sv) & !grepl("normal", sv)), rownames(meta))
is_cancer <- colnames(M) %in% names(status)[status == 1]

# KNN imputation (label-free; done once, as before)
M2 <- impute.knn(M)$data

# ---- exclude the 18 GSE20080 dysplasia samples ('case-HPVpos'); keep its 30 cytologically normal controls ----
# needs GSE20080_metadata.csv (saved from GEO). These samples were wrongly treated as normal before.
m20 <- read.csv("GSE20080_metadata.csv", row.names = 1, check.names = FALSE)
dys_ids <- rownames(m20)[m20[["diseasestatus:ch1"]] == "case-HPVpos"]
is_dys <- colnames(M) %in% dys_ids
cat("GSE20080 dysplasia samples excluded:", sum(is_dys), "(expect 18)\n")
stopifnot(sum(is_dys) == 18)
M <- M[, !is_dys]; M2 <- M2[, !is_dys]; bt <- bt[!is_dys]; y_all <- y_all[!is_dys]; is_cancer <- is_cancer[!is_dys]

# ---- sanity checks: these MUST match what you saw before ----
cat("Cancer samples:", sum(is_cancer), "(expect 48)\n")
cat("Normal by dataset:\n"); print(table(bt[!is_cancer]))   # expect 152 / 30 / 15
cat("Normal mean age:", round(mean(y_all[!is_cancer]), 2), "| median:", median(y_all[!is_cancer]), "| range:", paste(range(y_all[!is_cancer]), collapse = "-"), "\n")
stopifnot(sum(is_cancer) == 48, sum(!is_cancer) == 197)

keep <- !is_cancer
Mn <- M2[, keep]; yn <- y_all[keep]; bn <- bt[keep]          # the 215 normal samples
k200 <- bn != "GSE30759"                                     # sensitivity subset without GSE30759 normals (now 182 samples)

xgb_params <- list(objective = "reg:squarederror", max_depth = 3, eta = 0.05,
                   subsample = 0.8, colsample_bytree = 0.8)

# ---- shared functions ----
select_top <- function(X, y, n = 300) {          # X = CpGs x samples (training only!)
  fit <- eBayes(lmFit(X, model.matrix(~ y)))
  rownames(topTable(fit, coef = 2, number = n, sort.by = "p"))
}
fit_xgb <- function(Xtr, ytr, nrounds = 200)
  xgb.train(params = xgb_params, data = xgb.DMatrix(Xtr, label = ytr), nrounds = nrounds, verbose = 0)
fit_en <- function(Xtr, ytr) cv.glmnet(Xtr, ytr, alpha = 0.5, nfolds = 5)
mae <- function(p, y) mean(abs(p - y))

# repeated 5-fold CV; returns one row per fold. limma runs INSIDE each fold.
run_cv <- function(Mx, y, b, times = 5, seed = 42) {
  set.seed(seed)
  tr_list <- createMultiFolds(y, k = 5, times = times)
  out <- lapply(names(tr_list), function(nm) {
    tr <- tr_list[[nm]]; te <- setdiff(seq_along(y), tr)
    cp <- select_top(Mx[, tr], y[tr])
    Xtr <- t(Mx[cp, tr]); Xte <- t(Mx[cp, te])
    en <- fit_en(Xtr, y[tr]); pe <- as.numeric(predict(en, Xte, s = en$lambda.min))
    px <- predict(fit_xgb(Xtr, y[tr]), xgb.DMatrix(Xte))
    bm <- tapply(y[tr], b[tr], mean)
    pd <- bm[b[te]]; pd[is.na(pd)] <- mean(y[tr])
    data.frame(fold = nm, mean_only = mae(mean(y[tr]), y[te]), dataset_only = mae(as.numeric(pd), y[te]),
               en = mae(pe, y[te]), xgb = mae(px, y[te]))
  })
  do.call(rbind, out)
}
summ <- function(df) {
  cols <- c("mean_only", "dataset_only", "en", "xgb")
  r <- rbind(mean = colMeans(df[, cols]), sd = apply(df[, cols], 2, sd))
  r <- rbind(r, diff_en_minus_xgb_mean = c(NA, NA, NA, mean(df$en - df$xgb)),
                diff_sd = c(NA, NA, NA, sd(df$en - df$xgb)))
  round(r, 3)
}
