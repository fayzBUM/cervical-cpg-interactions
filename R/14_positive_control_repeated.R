# 14_positive_control_repeated.R -- positive control repeated over 20 independent planted sets.
# Builds on 10c (same planting method: normal scores, above-median-variance CpGs, multiplicative and threshold forms,
# oracle check). Each "set" draws NEW planted CpG pairs AND a NEW 5-fold split, so the result is a detection RATE,
# not one example. The size-0 runs (nothing planted) give the null distribution of the XGBoost lead.
#
# SAFE TO STOP AND RESTART: every finished run is appended to pc14_runs.csv; on restart, finished runs are skipped.
# Expected time: roughly 1 minute per run, 180 runs in total (about 3 hours). Run it overnight if needed.
# Quick test first: set TEST <- TRUE (2 sets per setting, a few minutes), check it works, then set it back to FALSE.
# If you need to stop partway: the summary at the end works on whatever has finished.

source("00_common.R")   # run from the folder that holds the scripts and data files

TEST   <- FALSE
N_SETS <- if (TEST) 2 else 20
RUNS_CSV  <- if (TEST) "pc14_runs_TEST.csv"  else "pc14_runs.csv"
FOLDS_CSV <- if (TEST) "pc14_folds_TEST.csv" else "pc14_folds.csv"

## ---------- helpers (same as 10c) ----------
top_pairs_fold <- function(model, Xtr, K = 10) {
  pp <- ncol(Xtr); arr <- predict(model, xgb.DMatrix(Xtr), predinteraction = TRUE)
  m <- apply(abs(arr[, 1:pp, 1:pp, drop = FALSE]), c(2, 3), mean); rm(arr)
  idx <- which(upper.tri(m), arr.ind = TRUE)
  df <- data.frame(a = colnames(Xtr)[idx[, 1]], b = colnames(Xtr)[idx[, 2]], s = m[idx], stringsAsFactors = FALSE)
  head(df[order(-df$s), ], K)
}
key   <- function(a, b) paste(pmin(a, b), pmax(a, b))
nscore <- function(v) qnorm((rank(v, ties.method = "average") - 0.5) / length(v))
planted_term <- function(P, form) {
  t <- rowSums(sapply(seq_len(nrow(P)), function(k) {
    a <- nscore(Mn[P[k, 1], ]); b <- nscore(Mn[P[k, 2], ])
    if (form == "product") a * b else as.numeric(a > 0 & b > 0) }))
  (t - mean(t)) / sd(t)
}
maxz <- function(t) max(abs((t - mean(t)) / sd(t)))

## ---------- candidate CpGs for planting (as in 10c) ----------
sdv <- apply(Mn, 1, sd); varok <- names(sdv)[sdv > median(sdv)]
rk  <- rownames(topTable(eBayes(lmFit(Mn, model.matrix(~ yn))), coef = 2, number = Inf, sort.by = "p"))
rkv <- rk[rk %in% varok]
poolA <- rkv[11:100]          # variable CpGs WITH age effects (not the very top 10)
poolB <- tail(rkv, 3000)      # variable CpGs WITHOUT age association

## ---------- the settings ----------
# scenario A: sizes 0 (null), 2, 3, 5 years for both forms; scenario B: size 5 for both forms (to confirm it is invisible)
settings <- rbind(
  data.frame(scenario = "A", form = "none",      size = 0),
  expand.grid(scenario = "A", form = c("product", "threshold"), size = c(2, 3, 5), stringsAsFactors = FALSE),
  data.frame(scenario = "B", form = c("product", "threshold"), size = 5))
settings$scenario <- as.character(settings$scenario); settings$form <- as.character(settings$form)
cat("Settings:", nrow(settings), "x", N_SETS, "sets =", nrow(settings) * N_SETS, "runs\n")

## ---------- one run ----------
one_run <- function(sc, form, s, set_id) {
  set.seed(1000 * set_id + 7)                                  # same seed for a set across settings:
  pool <- if (sc == "A") poolA else poolB                       # same planted CpGs and same folds within a set
  P <- matrix(sample(pool, 6), ncol = 2, byrow = TRUE)
  folds <- createFolds(yn, k = 5)
  term <- if (form == "none") rep(0, length(yn)) else planted_term(P, form)
  y <- yn + s * term; pk <- key(P[, 1], P[, 2])
  do.call(rbind, lapply(seq_along(folds), function(f) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    cp <- select_top(Mn[, tr], y[tr]); Xtr <- t(Mn[cp, tr]); Xte <- t(Mn[cp, te])
    en <- fit_en(Xtr, y[tr]); m_en <- mae(as.numeric(predict(en, Xte, s = en$lambda.min)), y[te])
    m_or <- NA
    if (form != "none") {
      eo <- fit_en(cbind(Xtr, oracle = term[tr]), y[tr])
      m_or <- mae(as.numeric(predict(eo, cbind(Xte, oracle = term[te]), s = eo$lambda.min)), y[te])
    }
    xg <- fit_xgb(Xtr, y[tr]); m_xg <- mae(predict(xg, xgb.DMatrix(Xte)), y[te])
    tp <- top_pairs_fold(xg, Xtr, 10)
    data.frame(fold = f, en = m_en, xgb = m_xg, oracle = m_or,
               selected = mean(as.vector(P) %in% cp),
               recovered = if (form == "none") NA else mean(pk %in% key(tp$a, tp$b)),
               any_recovered = if (form == "none") NA else as.numeric(any(pk %in% key(tp$a, tp$b))),
               max_abs_z = if (form == "none") NA else maxz(term))
  }))
}

## ---------- main loop with checkpointing ----------
done <- if (file.exists(RUNS_CSV)) read.csv(RUNS_CSV, stringsAsFactors = FALSE)$run_id else character(0)
cat("Already finished:", length(done), "runs\n")
t0 <- Sys.time(); n_new <- 0
for (set_id in seq_len(N_SETS)) for (i in seq_len(nrow(settings))) {
  st <- settings[i, ]; run_id <- paste(st$scenario, st$form, st$size, set_id, sep = "_")
  if (run_id %in% done) next
  r <- one_run(st$scenario, st$form, st$size, set_id)
  r$run_id <- run_id
  row <- data.frame(run_id = run_id, scenario = st$scenario, form = st$form, size = st$size, set = set_id,
                    EN = mean(r$en), XGB = mean(r$xgb), lead = mean(r$en - r$xgb),
                    oracle_gain = mean(r$en - r$oracle), selected = mean(r$selected),
                    recovered = mean(r$recovered), folds_any_recovered = sum(r$any_recovered),
                    max_abs_z = r$max_abs_z[1])
  write.table(row, RUNS_CSV, sep = ",", row.names = FALSE, col.names = !file.exists(RUNS_CSV), append = TRUE)
  write.table(r, FOLDS_CSV, sep = ",", row.names = FALSE, col.names = !file.exists(FOLDS_CSV), append = TRUE)
  n_new <- n_new + 1; gc(verbose = FALSE)
  el <- as.numeric(difftime(Sys.time(), t0, units = "mins"))
  left <- nrow(settings) * N_SETS - length(done) - n_new
  cat(sprintf("[%s] %-22s lead %+.2f | %.1f min so far, ~%.0f min left\n", format(Sys.time(), "%H:%M"), run_id,
              row$lead, el, el / n_new * left))
}

## ---------- summary ----------
R <- read.csv(RUNS_CSV, stringsAsFactors = FALSE)
null_lead <- R$lead[R$form == "none"]
thr <- if (length(null_lead) >= 5) quantile(null_lead, 0.95) else NA
cat("\nNull (nothing planted):", length(null_lead), "sets; XGBoost lead mean", round(mean(null_lead), 3),
    "SD", round(sd(null_lead), 3), "| 95th percentile =", round(thr, 3), "years\n")
cat("Real data for comparison: XGBoost lead 0.04 years (25-fold primary analysis)\n")

grp <- unique(R[R$form != "none", c("scenario", "form", "size")])
grp <- grp[order(grp$scenario, grp$form, grp$size), ]
tab <- do.call(rbind, lapply(seq_len(nrow(grp)), function(i) {
  g <- grp[i, ]; d <- R[R$scenario == g$scenario & R$form == g$form & R$size == g$size, ]
  data.frame(scenario = g$scenario, form = g$form, size_years = g$size, n_sets = nrow(d),
             lead_mean = mean(d$lead), lead_sd = sd(d$lead),
             detected_by_lead = mean(d$lead > thr),                 # share of sets where XGB lead beats the null 95th pct
             oracle_learnable = mean(d$oracle_gain > 0.1),          # share of sets where the planted effect is learnable
             planted_selected = mean(d$selected),
             shap_pairs_recovered = mean(d$recovered),              # share of planted pairs in fold top-10 pairs
             shap_any_pair_3of5 = mean(d$folds_any_recovered >= 3), # share of sets where a planted pair is top-10 in >=3 folds
             max_abs_z_median = median(d$max_abs_z))
}))
num <- sapply(tab, is.numeric); tab[num] <- lapply(tab[num], round, 3)
cat("\n== REPEATED POSITIVE CONTROL: detection rates over", N_SETS, "planted sets per setting ==\n")
print(tab, row.names = FALSE)
cat("\nHow to read: detected_by_lead = how often XGBoost pulls ahead of Elastic Net by more than it ever does by chance;",
    "shap_* = how often SHAP finds the planted pairs; oracle_learnable should be high, or that row cannot be interpreted.\n")
write.csv(tab, if (TEST) "pc14_summary_TEST.csv" else "pc14_summary.csv", row.names = FALSE)

## ---------- figure ----------
png(if (TEST) "Figure_pc14_TEST.png" else "Figure_pc14_detection.png", width = 3000, height = 1350, res = 300)
par(mfrow = c(1, 2), mar = c(4.5, 4.5, 2.5, 1), family = "sans")
A <- tab[tab$scenario == "A", ]; col <- c(product = "#E97132", threshold = "#156082")
plot(NA, xlim = c(0, 5), ylim = c(0, 1), xlab = "Planted interaction size (SD, years)",
     ylab = "Detection rate", main = "A. How often is it detected?", las = 1, cex.main = 1)
for (f in c("product", "threshold")) {
  d <- rbind(data.frame(size_years = 0, detected_by_lead = 0.05, shap_any_pair_3of5 = 0), A[A$form == f, c("size_years", "detected_by_lead", "shap_any_pair_3of5")])
  lines(d$size_years, d$detected_by_lead, type = "b", pch = 19, col = col[f], lwd = 2)
  lines(d$size_years, d$shap_any_pair_3of5, type = "b", pch = 1, lty = 2, col = col[f], lwd = 2)
}
legend("topleft", bty = "n", cex = 0.75, lwd = 2, pch = c(19, 19, 19, 1), lty = c(1, 1, 1, 2),
       col = c(col, "grey40", "grey40"),
       legend = c("Multiplicative", "Threshold", "Model gain (XGBoost beats null)", "SHAP finds a planted pair")[c(1, 2, 3, 4)])
boxs <- split(R$lead[R$scenario == "A"], paste(R$form, R$size)[R$scenario == "A"])
ord <- c("none 0", "product 2", "product 3", "product 5", "threshold 2", "threshold 3", "threshold 5")
ord <- ord[ord %in% names(boxs)]
boxplot(boxs[ord], names = c("none", "x2", "x3", "x5", "t2", "t3", "t5")[match(ord, c("none 0", "product 2", "product 3", "product 5", "threshold 2", "threshold 3", "threshold 5"))],
        col = c("grey85", rep("#F4B183", 3), rep("#9DC3E6", 3))[match(ord, c("none 0", "product 2", "product 3", "product 5", "threshold 2", "threshold 3", "threshold 5"))],
        ylab = "XGBoost lead over Elastic Net (years)", main = "B. XGBoost lead per planted set", las = 1, cex.main = 1)
abline(h = 0.04, lty = 2, col = "red"); abline(h = thr, lty = 3, col = "grey30")
legend("topleft", bty = "n", cex = 0.75, lty = c(2, 3), col = c("red", "grey30"),
       legend = c("Real data (0.04 y)", "Null 95th percentile"))
mtext("x = multiplicative, t = threshold; number = size in years", side = 1, line = 3.3, cex = 0.7)
dev.off()
cat("Figure saved. Summary saved to pc14_summary.csv.\n")
