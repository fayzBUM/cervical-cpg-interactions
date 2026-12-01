# P0_get_geo_data.R -- downloads the three cervical datasets from GEO with GEOquery and saves, for each,
#   GSExxxxx_beta_matrix.csv  (beta values, CpGs x samples; from exprs())
#   GSExxxxx_metadata.csv     (sample annotations: age, HPV status, outcome ...; from pData())
# The original files were made this way on 11 June 2026 (beta matrix and metadata saved in the same minute for each
# dataset). GSE20080_metadata.csv was saved again on 12 November 2026 when the dysplasia samples were excluded.
# If a GSExxxxx_series_matrix.txt.gz file is already in the folder, it is read instead of downloading again.
suppressPackageStartupMessages({ library(GEOquery); library(Biobase) })
for (g in c("GSE30758", "GSE20080", "GSE30759")) {
  f <- paste0(g, "_series_matrix.txt.gz")
  es <- if (file.exists(f)) getGEO(filename = f, GSEMatrix = TRUE, getGPL = FALSE) else getGEO(g, GSEMatrix = TRUE, getGPL = FALSE)[[1]]
  write.csv(exprs(es), paste0(g, "_beta_matrix.csv"))
  write.csv(pData(es), paste0(g, "_metadata.csv"))
  cat(g, ":", nrow(es), "CpGs x", ncol(es), "samples saved\n")
}
