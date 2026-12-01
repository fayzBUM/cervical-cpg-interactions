# 14b_shuffled_term_control.R -- is the XGBoost gain in script 14 caused by the INTERACTION, or just by adding
# heavy-tailed extra variation to age? Script 14 showed XGBoost gains even in scenario B, where the planted CpGs are
# never selected, so the trees cannot be learning the planted pair there.
# Test: use exactly the same planted terms as script 14 (same sets, same folds, same sizes), but SHUFFLE the term
# across samples. The extra age variation then has the same size and the same heavy tails, but no link to any CpG.
# If XGBoost gains about as much as in script 14, the gain is about outlier-like variation, not interactions.
# About 60 runs, ~15-20 minutes. Safe to stop and restart (results saved after each run).

source("00_common.R")   # run from the folder that holds the scripts and data files
N_SETS <- 20; RUNS_CSV <- "pc14b_runs.csv"

nscore <- function(v) qnorm((rank(v, ties.method = "average") - 0.5) / length(v))
planted_term <- function(P, form) {
  t <- rowSums(sapply(seq_len(nrow(P)), function(k) {
    a <- nscore(Mn[P[k, 1], ]); b <- nscore(Mn[P[k, 2], ])
    if (form == "product") a * b else as.numeric(a > 0 & b > 0) }))
  (t - mean(t)) / sd(t)
}
sdv <- apply(Mn, 1, sd); varok <- names(sdv)[sdv > median(sdv)]
rk  <- rownames(topTable(eBayes(lmFit(Mn, model.matrix(~ yn))), coef = 2, number = Inf, sort.by = "p"))
rkv <- rk[rk %in% varok]; poolA <- rkv[11:100]

settings <- data.frame(form = c("product", "product", "threshold"), size = c(3, 5, 5), stringsAsFactors = FALSE)

one_run <- function(form, s, set_id) {
  set.seed(1000 * set_id + 7)                                 # identical to script 14: same pairs, same folds
  P <- matrix(sample(poolA, 6), ncol = 2, byrow = TRUE)
  folds <- createFolds(yn, k = 5)
  term <- planted_term(P, form)
  set.seed(5000 + set_id); term <- sample(term)               # SHUFFLE: same values, no link to the CpGs
  y <- yn + s * term
  r <- do.call(rbind, lapply(seq_along(folds), function(f) {
    te <- folds[[f]]; tr <- setdiff(seq_along(y), te)
    cp <- select_top(Mn[, tr], y[tr]); Xtr <- t(Mn[cp, tr]); Xte <- t(Mn[cp, te])
    en <- fit_en(Xtr, y[tr]); xg <- fit_xgb(Xtr, y[tr])
    c(en = mae(as.numeric(predict(en, Xte, s = en$lambda.min)), y[te]), xgb = mae(predict(xg, xgb.DMatrix(Xte)), y[te]))
  }))
  colMeans(r)
}

done <- if (file.exists(RUNS_CSV)) read.csv(RUNS_CSV, stringsAsFactors = FALSE)$run_id else character(0)
for (set_id in seq_len(N_SETS)) for (i in seq_len(nrow(settings))) {
  st <- settings[i, ]; run_id <- paste("A", st$form, "shuffled", st$size, set_id, sep = "_")
  if (run_id %in% done) next
  m <- one_run(st$form, st$size, set_id)
  row <- data.frame(run_id = run_id, form = st$form, size = st$size, set = set_id, EN = m["en"], XGB = m["xgb"],
                    lead = m["en"] - m["xgb"])
  suppressWarnings(write.table(row, RUNS_CSV, sep = ",", row.names = FALSE, col.names = !file.exists(RUNS_CSV), append = TRUE))
  cat(sprintf("[%s] %-28s lead %+.2f\n", format(Sys.time(), "%H:%M"), run_id, row$lead)); gc(verbose = FALSE)
}

S <- read.csv(RUNS_CSV, stringsAsFactors = FALSE)
R14 <- read.csv("pc14_runs.csv", stringsAsFactors = FALSE)
thr <- quantile(R14$lead[R14$form == "none"], 0.95)
cmp <- do.call(rbind, lapply(seq_len(nrow(settings)), function(i) {
  st <- settings[i, ]
  a <- R14[R14$scenario == "A" & R14$form == st$form & R14$size == st$size, c("set", "lead")]
  b <- S[S$form == st$form & S$size == st$size, c("set", "lead")]
  m <- merge(a, b, by = "set", suffixes = c("_interaction", "_shuffled"))
  data.frame(form = st$form, size_years = st$size, n_sets = nrow(m),
             lead_interaction = mean(m$lead_interaction), lead_shuffled = mean(m$lead_shuffled),
             extra_from_interaction = mean(m$lead_interaction - m$lead_shuffled),
             extra_sd = sd(m$lead_interaction - m$lead_shuffled),
             detected_interaction = mean(m$lead_interaction > thr), detected_shuffled = mean(m$lead_shuffled > thr))
}))
num <- sapply(cmp, is.numeric); cmp[num] <- lapply(cmp[num], round, 3)
cat("\n== Interaction vs the same term shuffled (scenario A; XGBoost lead in years) ==\n"); print(cmp, row.names = FALSE)
cat("\nextra_from_interaction = how much of XGBoost's gain is due to the real CpG-CpG link (paired by set).\n")
write.csv(cmp, "pc14b_summary.csv", row.names = FALSE)
