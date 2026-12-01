# run_all.R -- runs the cervical analyses on the corrected 197 normal samples, EACH IN ITS OWN FRESH R PROCESS
# (so packages loaded by one script cannot break the next), and writes all printed output to a log file.
# To rerun only some scripts, list them in 'only', e.g. only <- c("09_tuning.R", "10c_positive_control_v2.R")
only <- NULL
log_name <- "run_all_log.txt"

d <- getwd()   # run from the folder that holds the scripts and data files
scripts <- c("01_primary_cv.R", "02_leakage_audit.R", "02b_leak_decomposition.R", "02c_mechanism_tests.R",
             "03_interaction_ablation.R", "04_genomic_context.R", "05_final_shap.R", "05b_controls.R",
             "06_six_models.R", "07_blood_tumour_interactions.R", "08_pathway_enrichment.R", "09_tuning.R",
             "10c_positive_control_v2.R")
if (!is.null(only)) scripts <- only
if (is.null(only)) {   # back up old results once, before a full rerun
  bk <- file.path(d, "results_before_dysplasia_fix"); dir.create(bk, showWarnings = FALSE)
  old <- list.files(d, pattern = "(_215|_07|_08|_09|_10b|_10c|_05b|positive_control_10)\\.(rds|csv)$|\\.png$")
  file.copy(file.path(d, old), bk, overwrite = FALSE)
}
rs <- file.path(R.home("bin"), ifelse(.Platform$OS.type == "windows", "Rscript.exe", "Rscript"))
con <- file(log_name, open = "wt")
for (s in scripts) {
  hdr <- paste0("\n\n####################  ", s, "  | started ", format(Sys.time()), "  ####################")
  cat(hdr, "\n"); writeLines(hdr, con)
  out <- suppressWarnings(system2(rs, shQuote(file.path(d, s)), stdout = TRUE, stderr = TRUE))
  st <- attr(out, "status"); res <- if (is.null(st) || st == 0) "OK" else paste("FAILED (exit status", st, ")")
  writeLines(out, con)
  ftr <- paste0("####################  ", s, "  | ", res, " | finished ", format(Sys.time()), "  ####################")
  cat(ftr, "\n"); writeLines(ftr, con); flush(con)
}
close(con); cat("All done. Output saved to", log_name, "\n")
