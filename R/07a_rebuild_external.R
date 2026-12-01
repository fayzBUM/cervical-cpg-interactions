# 07a_rebuild_external.R -- rebuild the blood (GSE40279) and tumour (TCGA-CESC) matrices keeping ALL probes shared with the
# 27K cervical data (the old *_clean.rds files held only 264 / 282 probes). Same samples and ages as the old clean files.
# Needs: install.packages(c("data.table", "R.utils"))   (R.utils lets fread read .gz files)
d <- getwd()   # run from the folder that holds the scripts and data files
suppressPackageStartupMessages(library(data.table))
l1 <- readRDS("GSE30758_clean.rds"); l2 <- readRDS("GSE20080_clean.rds"); l3 <- readRDS("GSE30759_clean.rds")
probes27k <- Reduce(intersect, list(rownames(l1$beta), rownames(l2$beta), rownames(l3$beta)))
cat("27K cervical probes:", length(probes27k), "\n")


# maps GSM accession names (old clean file) to the raw numeric column names (X1001...) using the GEO series-matrix metadata
map_blood <- function(raw_names, old_names) {
  gse <- GEOquery::getGEO(filename = "GSE40279_series_matrix.txt.gz", GSEMatrix = TRUE, getGPL = FALSE)
  pd <- Biobase::pData(gse); rawdig <- gsub("\\D", "", raw_names)
  for (cn in colnames(pd)) {
    v <- gsub("\\D", "", as.character(pd[[cn]]))
    if (all(old_names %in% rownames(pd)) && mean(v[match(old_names, rownames(pd))] %in% rawdig) > 0.95 && !anyDuplicated(v)) {
      cat("  matched raw columns through metadata column:", cn, "\n")
      return(match(v[match(old_names, rownames(pd))], rawdig)) } }
  cat("  could not match automatically. Metadata columns and first values:\n"); print(head(pd[, 1:min(6, ncol(pd))], 3)); rep(NA_integer_, length(old_names))
}

rebuild <- function(raw_file, old_file, out_file, label, mapper = NULL) {
  if (file.exists(out_file)) { cat("\n", label, ": ", out_file, "already exists, skipping\n"); return(invisible(NULL)) }
  old <- readRDS(old_file); ob <- as.matrix(old$beta); oa <- if (!is.null(old$age)) old$age else old$ages
  cat("\n", label, ": reading", raw_file, "(can take a few minutes)\n")
  dt <- fread(raw_file, header = TRUE, data.table = TRUE, check.names = FALSE)
  ids <- as.character(dt[[1]]); cat("  raw dimensions:", nrow(dt), "probes x", ncol(dt) - 1, "columns\n")
  keep <- ids %in% probes27k; dt <- dt[keep]; ids <- ids[keep]
  X <- as.matrix(dt[, -1]); rownames(X) <- ids; rm(dt); gc()
  mode(X) <- "numeric"
  m <- if (is.null(mapper)) match(colnames(ob), colnames(X)) else mapper(colnames(X), colnames(ob))
  if (anyNA(m)) { cat("  raw column names (first 5):", head(colnames(X), 5), "\n  old column names (first 5):", head(colnames(ob), 5), "\n")
    stop("Sample names in the raw file do not match the old clean file; check the sample names printed above") }
  X <- X[, m, drop = FALSE]; a <- as.numeric(oa)
  na_frac <- rowMeans(is.na(X)); X <- X[na_frac <= 0.2, , drop = FALSE]
  cat("  kept", nrow(X), "probes (<= 20% missing) x", ncol(X), "samples; age range", round(min(a, na.rm = TRUE), 1), "-", round(max(a, na.rm = TRUE), 1), "\n")
  colnames(X) <- colnames(ob)   # columns are already in the old order (via m); use the old sample names
  saveRDS(list(beta = X, age = a), out_file); cat("  saved", out_file, "\n")
}
rebuild("GSE40279_average_beta.txt.gz", "gse40279_clean.rds", "gse40279_27k_overlap.rds", "Blood GSE40279", mapper = map_blood)
rebuild("TCGA.CESC.sampleMap_HumanMethylation450.gz", "tcga_clean.rds", "tcga_27k_overlap.rds", "Tumour TCGA-CESC")
cat("\nDone. Now run 07_blood_tumour_interactions.R.\n")
