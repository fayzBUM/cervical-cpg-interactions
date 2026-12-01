# P1_make_cervical_clean.R -- builds GSE30758_clean.rds, GSE20080_clean.rds, GSE30759_clean.rds and
# merged_combat_clean.rds (taken from the original Phase 1-2 analysis script).
# Input: the GSE*_beta_matrix.csv and GSE*_metadata.csv files made by P0. All 263 samples are kept here; the 18 GSE20080
# dysplasia samples and 48 GSE30759 cancers are removed later, in 00_common.R.
suppressPackageStartupMessages({ library(impute); library(sva) })

make_clean <- function(g, age_col) {
  beta <- read.csv(paste0(g, "_beta_matrix.csv"), row.names = 1, check.names = FALSE)
  meta <- read.csv(paste0(g, "_metadata.csv"), row.names = 1, check.names = FALSE)
  age  <- as.numeric(meta[[age_col]]); names(age) <- rownames(meta)
  common <- intersect(colnames(beta), names(age))
  beta <- beta[, common]; age <- age[common]
  stopifnot(identical(colnames(beta), names(age)))
  cat(g, ":", nrow(beta), "CpGs x", ncol(beta), "samples; missing ages:", sum(is.na(age)), "\n")
  saveRDS(list(beta = beta, age = age, meta = meta), paste0(g, "_clean.rds"))
}
make_clean("GSE30758", "age.ch1")         # expect 152 samples
make_clean("GSE20080", "ageatdraw.ch1")   # expect 48 samples
make_clean("GSE30759", "age.ch1")         # expect 63 samples

# ---- merge, KNN-impute, ComBat (exploratory step) ----
# The analysis scripts use ONLY the ages from merged_combat_clean.rds. The ComBat-corrected values (corrected with
# age as a covariate on all samples) are not used, because that leaks age; see 02_leakage_audit.R and 02c.
l <- lapply(c("GSE30758", "GSE20080", "GSE30759"), function(g) readRDS(paste0(g, "_clean.rds")))
probes <- Reduce(intersect, lapply(l, function(x) rownames(x$beta)))
merged_beta <- do.call(cbind, lapply(l, function(x) x$beta[probes, ]))
merged_age  <- unlist(lapply(l, `[[`, "age"))
batch <- rep(c("GSE30758", "GSE20080", "GSE30759"), sapply(l, function(x) ncol(x$beta)))
stopifnot(identical(colnames(merged_beta), names(merged_age)))
cat("Merged:", nrow(merged_beta), "CpGs x", ncol(merged_beta), "samples\n")   # expect 27,578 x 263

merged_beta_clean <- impute.knn(as.matrix(merged_beta))$data
combat_beta <- ComBat(dat = merged_beta_clean, batch = batch, mod = model.matrix(~ merged_age), par.prior = TRUE)
saveRDS(list(beta = combat_beta, age = merged_age, batch = batch), "merged_combat_clean.rds")
cat("Saved the three *_clean.rds files and merged_combat_clean.rds\n")
