# P2_make_external_clean.R -- builds gse40279_clean.rds (blood) and tcga_clean.rds (tumour), which give
# 07a_rebuild_external.R the sample IDs and ages (taken from the original blood/tumour comparison steps).
# 07a uses only the sample names and ages from these files; it re-reads all 27K-overlap probes from the raw downloads.
# Difference from the original: there, the beta matrix was cut to an exploratory top-300 CpG list; here it is cut
# to the 27K cervical probes. The samples and ages are the same, so 07a gives the same output.
# Inputs: GSE40279_series_matrix.txt.gz, GSE40279_sample_key.txt.gz, GSE40279_average_beta.txt.gz,
#         TCGA.CESC.sampleMap_HumanMethylation450.gz, TCGA.CESC.sampleMap_CESC_clinicalMatrix, and P1's *_clean.rds.
# Needs: data.table, R.utils, impute
suppressPackageStartupMessages({ library(data.table); library(impute) })
l <- lapply(c("GSE30758", "GSE20080", "GSE30759"), function(g) readRDS(paste0(g, "_clean.rds")))
probes27k <- Reduce(intersect, lapply(l, function(x) rownames(x$beta)))

read_subset <- function(f) {   # read a large methylation file and keep only the 27K probes
  dt <- fread(f, header = TRUE, check.names = FALSE); ids <- as.character(dt[[1]])
  keep <- ids %in% probes27k; X <- as.matrix(dt[keep, -1]); rownames(X) <- ids[keep]; rm(dt); gc(); X
}

# ---- Blood, GSE40279 (656 samples) ----
con <- gzfile("GSE40279_series_matrix.txt.gz", "rt"); hdr <- readLines(con, n = 100); close(con)
char_lines <- hdr[startsWith(hdr, "!Sample_characteristics_ch1")]
age_vals <- strsplit(char_lines[1], "\t")[[1]][-1]                       # first characteristics line = "age (y): 67"
age_40279 <- as.numeric(gsub(".*age \\(y\\):\\s*([0-9.]+).*", "\\1", age_vals))
gsm <- gsub("\"", "", strsplit(hdr[startsWith(hdr, "!Sample_geo_accession")], "\t")[[1]][-1])
names(age_40279) <- gsm
sample_key <- fread("GSE40279_sample_key.txt.gz")                       # row order matches the GSM order
mapping <- data.frame(gsm = gsm, xnum = paste0("X", sample_key$V2))
B <- read_subset("GSE40279_average_beta.txt.gz")
matched_gsm <- mapping$gsm[match(colnames(B), mapping$xnum)]; stopifnot(!anyNA(matched_gsm))
colnames(B) <- matched_gsm
saveRDS(list(beta = B, age = age_40279[matched_gsm]), "gse40279_clean.rds")
cat("Blood:", ncol(B), "samples; age", range(age_40279[matched_gsm]), "\n")

# ---- Tumour, TCGA-CESC ----
clinical <- read.delim("TCGA.CESC.sampleMap_CESC_clinicalMatrix", stringsAsFactors = FALSE)
age_tcga <- clinical$age_at_initial_pathologic_diagnosis; names(age_tcga) <- clinical$sampleID
Tm <- read_subset("TCGA.CESC.sampleMap_HumanMethylation450.gz")
common <- intersect(colnames(Tm), names(age_tcga))
Tm <- Tm[, common]; a <- age_tcga[common]
valid <- !is.na(a); Tm <- Tm[, valid]; a <- a[valid]
Tm <- impute.knn(Tm)$data
saveRDS(list(beta = Tm, age = a), "tcga_clean.rds")
cat("Tumour:", ncol(Tm), "samples; age", range(a), "\n")
