# 12_thesis_figures.R -- makes all data figures for the thesis from the SAVED results (no analyses are rerun,
# except two quick refits for Figures 4.1 and 4.6). Output: folder 'thesis_figures', 300 dpi PNG, numbered by chapter.
# Each figure is made independently: if one fails, the others are still saved and the error is printed.
d <- getwd()   # run from the folder that holds the scripts and data files
if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
suppressPackageStartupMessages(library(ggplot2))
out <- file.path(d, "thesis_figures"); dir.create(out, showWarnings = FALSE)
col_lin <- "#2E75B6"; col_non <- "#E07B39"; col_base <- "#9E9E9E"; col_dark <- "#1F3864"
th <- theme_minimal(base_size = 12) +
  theme(panel.grid.minor = element_blank(), plot.title = element_text(face = "bold", size = 13),
        plot.subtitle = element_text(colour = "grey30", size = 10.5), legend.position = "bottom")
save <- function(p, name, w = 7.5, h = 5) { ggsave(file.path(out, name), p, width = w, height = h, dpi = 300, bg = "white"); cat("saved", name, "\n") }
safe <- function(name, expr) tryCatch(expr, error = function(e) cat("FAILED", name, ":", conditionMessage(e), "\n"))
ann <- if (file.exists("GPL8490_annotation.csv")) read.csv("GPL8490_annotation.csv", check.names = FALSE) else NULL
gm  <- if (file.exists("gene_map_215.csv")) read.csv("gene_map_215.csv", stringsAsFactors = FALSE) else NULL
gene_of <- function(cpg) { g <- rep(NA_character_, length(cpg))
  if (!is.null(gm)) g <- as.character(gm$gene)[match(cpg, gm$CpG)]
  if (!is.null(ann)) { a <- as.character(ann$Symbol)[match(cpg, ann$ID)]; g[is.na(g)] <- a[is.na(g)] }
  g }
lab_of <- function(cpg) { g <- gene_of(cpg); ifelse(is.na(g) | g == "", cpg, paste0(cpg, " (", g, ")")) }
core <- c("cg22736354", "cg04084157", "cg14859417", "cg03734874", "cg25044651")
pc <- readRDS("primary_cv_215.rds")$res215                     # primary result (197 samples)
real_gap <- mean(pc$en - pc$xgb)

## ---------- Figure 3.3: age distribution by group ----------
safe("3.3", {
  l1 <- readRDS("GSE30758_clean.rds"); l2 <- readRDS("GSE20080_clean.rds"); l3 <- readRDS("GSE30759_clean.rds")
  ids <- c(colnames(l1$beta), colnames(l2$beta), colnames(l3$beta))
  ds <- c(rep("GSE30758", ncol(l1$beta)), rep("GSE20080", ncol(l2$beta)), rep("GSE30759", ncol(l3$beta)))
  mc <- readRDS("merged_combat_clean.rds"); age <- if (!is.null(mc$ages)) mc$ages else mc$age
  if (!is.null(names(age))) age <- age[ids]; age <- as.numeric(age)
  m59 <- read.csv("GSE30759_metadata.csv", row.names = 1, check.names = FALSE)
  sc <- intersect(c("status(0=normal,1=cancer):ch1", "status.0.normal.1.cancer..ch1"), colnames(m59))[1]
  st59 <- as.character(m59[[sc]])[match(ids, rownames(m59))]
  m20 <- read.csv("GSE20080_metadata.csv", row.names = 1, check.names = FALSE)
  st20 <- as.character(m20[["diseasestatus:ch1"]])[match(ids, rownames(m20))]
  grp <- ifelse(ds == "GSE30758", "Normal smears (GSE30758)",
         ifelse(ds == "GSE20080", ifelse(st20 == "case-HPVpos", "Dysplasia (GSE20080, excluded)", "Normal smears (GSE20080)"),
                ifelse(st59 == "1", "Cancer (GSE30759, side analysis)", "Normal tissue (GSE30759)")))
  lv <- c("Normal smears (GSE30758)", "Normal smears (GSE20080)", "Normal tissue (GSE30759)", "Dysplasia (GSE20080, excluded)", "Cancer (GSE30759, side analysis)")
  df <- data.frame(age = age, group = factor(grp, levels = rev(lv)), set = ifelse(grepl("excluded|side", grp), "Excluded from main analysis", "Main analysis (197)"))
  p <- ggplot(df, aes(group, age, fill = set)) + geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.8) +
    geom_jitter(width = 0.15, size = 1.1, alpha = 0.5) + coord_flip() +
    scale_fill_manual(values = c("Main analysis (197)" = col_lin, "Excluded from main analysis" = col_non)) +
    labs(title = "Age distribution of the cervical samples", subtitle = "Cancer samples are much older than normal samples (age confound)",
         x = NULL, y = "Age (years)", fill = NULL) + th
  save(p, "Figure_3_3_age_distribution.png", 8.5, 4.8)
})

## ---------- Figure 4.2: six-model comparison ----------
safe("4.2", {
  sm <- readRDS("six_models_215.rds")$none
  sm$type <- ifelse(sm$model %in% c("Ridge", "LASSO", "ElasticNet"), "Linear (additive)", "Non-linear (can use interactions)")
  sm$model <- gsub("ElasticNet", "Elastic Net", gsub("RandomForest", "Random Forest", sm$model))
  sm$model <- reorder(sm$model, sm$mae, median)
  bl <- data.frame(y = c(mean(pc$mean_only), mean(pc$dataset_only)), lab = c("Guess the average age", "Know only the dataset"))
  p <- ggplot(sm, aes(model, mae, fill = type)) + geom_boxplot(width = 0.6, alpha = 0.85, outlier.size = 1) +
    geom_hline(data = bl, aes(yintercept = y), linetype = "dashed", colour = col_base) +
    geom_text(data = bl, aes(x = 0.6, y = y, label = lab), inherit.aes = FALSE, hjust = 0, vjust = -0.5, size = 3.4, colour = "grey35") +
    scale_fill_manual(values = c("Linear (additive)" = col_lin, "Non-linear (can use interactions)" = col_non)) +
    labs(title = "Six models predict age about equally well", subtitle = "197 normal cervical samples, 25 cross-validation folds",
         x = NULL, y = "Mean absolute error (years)", fill = NULL) + th
  save(p, "Figure_4_2_six_model_comparison.png")
})

## ---------- Figure 4.3: the leak ----------
safe("4.3", {
  mt <- readRDS("mechanism_tests_215.rds"); code <- sub(" .*", "", mt$scenario)
  labs_map <- c("0" = "No correction", "1" = "Original: age covariate (263 samples)", "1b" = "Age covariate, refitted (245)",
                "2" = "Batch only (no age)", "3" = "Age shuffled across samples", "4" = "Age shuffled within datasets",
                "5" = "Age + cancer covariates", "6" = "Cancer covariate only", "7" = "Random covariate")
  mt$lab <- factor(labs_map[code], levels = rev(labs_map[code]))
  long <- rbind(data.frame(lab = mt$lab, model = "Elastic Net", mae = mt$EN), data.frame(lab = mt$lab, model = "XGBoost", mae = mt$XGB))
  p <- ggplot(long, aes(lab, mae, fill = model)) + geom_col(position = position_dodge(0.75), width = 0.7) +
    geom_text(aes(label = sprintf("%.1f", mae)), position = position_dodge(0.75), hjust = -0.15, size = 3.2) +
    coord_flip(ylim = c(0, max(long$mae) * 1.15)) + scale_fill_manual(values = c("Elastic Net" = col_lin, "XGBoost" = col_non)) +
    labs(title = "The original XGBoost advantage came from leaked ages", subtitle = "Batch correction applied before testing; error on the 197 normal samples",
         x = NULL, y = "Mean absolute error (years)", fill = NULL) + th
  save(p, "Figure_4_3_leakage_tests.png", 8.5, 5.5)
})

## ---------- Figure 4.4: SHAP importance ----------
safe("4.4", {
  top <- head(gm, 20); top$lab <- lab_of(top$CpG); top$core <- ifelse(top$CpG %in% core, "Stable core CpG", "Other")
  p <- ggplot(top, aes(reorder(lab, mean_abs_SHAP), mean_abs_SHAP, fill = core)) + geom_col(width = 0.7) + coord_flip() +
    scale_fill_manual(values = c("Stable core CpG" = col_dark, "Other" = "#9DC3E6")) +
    labs(title = "Top 20 CpGs by importance (XGBoost, SHAP)", subtitle = "Stable core = in the top 20 in at least 8 of 10 folds",
         x = NULL, y = "Mean |SHAP| (years)", fill = NULL) + th
  save(p, "Figure_4_4_shap_importance.png", 7.5, 6)
})

## ---------- Figure 4.5: interaction heatmap ----------
safe("4.5", {
  fp <- read.csv("final_top_pairs_215.csv", stringsAsFactors = FALSE)
  top <- head(fp, 20); cps <- unique(c(top$CpG1, top$CpG2))
  sub <- fp[fp$CpG1 %in% cps & fp$CpG2 %in% cps, ]
  hm <- rbind(data.frame(a = sub$CpG1, b = sub$CpG2, s = sub$strength), data.frame(a = sub$CpG2, b = sub$CpG1, s = sub$strength))
  ord <- names(sort(table(c(top$CpG1, top$CpG2)), decreasing = TRUE))
  hm$a <- factor(lab_of(hm$a), levels = lab_of(ord)); hm$b <- factor(lab_of(hm$b), levels = rev(lab_of(ord)))
  p <- ggplot(hm, aes(a, b, fill = s)) + geom_tile(colour = "white") +
    scale_fill_gradient(low = "#FFF2CC", high = "#C00000", name = "Mean |SHAP\ninteraction|\n(years)") +
    labs(title = "Strongest CpG-CpG interactions (final model)", subtitle = "Pairs cluster around a few hub CpGs; all values are below 0.1 year",
         x = NULL, y = NULL) + th + theme(axis.text.x = element_text(angle = 60, hjust = 1, size = 8), axis.text.y = element_text(size = 8),
                                          legend.position = "right", panel.grid = element_blank())
  save(p, "Figure_4_5_interaction_heatmap.png", 9, 7.5)
})

## ---------- Figure 4.7: positive control ----------
safe("4.7", {
  t10 <- readRDS("positive_control_10c.rds")$tab; t10$form <- as.character(t10$form)
  base <- t10[t10$form == "none", ]
  dd <- rbind(transform(base, form = "product"), transform(base, form = "threshold"), t10[t10$form != "none", ])
  dd$form <- ifelse(dd$form == "product", "Multiplicative", "Threshold (both high)")
  dd$scen <- ifelse(dd$scenario == "A", "A: planted CpGs have age effects", "B: planted CpGs have no age effect")
  p <- ggplot(dd, aes(effect_sd_years, EN_minus_XGB, colour = form)) +
    geom_hline(yintercept = 0, colour = "grey60") +
    geom_hline(yintercept = real_gap, linetype = "dashed", colour = col_dark) +
    geom_errorbar(aes(ymin = EN_minus_XGB - gap_sd, ymax = EN_minus_XGB + gap_sd), width = 0.25, position = position_dodge(0.4)) +
    geom_point(size = 2.6, position = position_dodge(0.4)) + geom_line(position = position_dodge(0.4)) +
    facet_wrap(~ scen) + scale_colour_manual(values = c("Multiplicative" = col_non, "Threshold (both high)" = col_lin)) +
    scale_x_continuous(breaks = c(0, 3, 5)) +
    labs(title = "Planted interactions: would XGBoost have pulled ahead?",
         subtitle = paste0("Dashed line = real data (lead ", sprintf("%.2f", real_gap), " years). SHAP found 0 of 3 planted pairs in every setting."),
         x = "Planted interaction size (SD, years)", y = "XGBoost lead over Elastic Net (years)", colour = NULL) + th
  save(p, "Figure_4_7_positive_control.png", 9, 5)
})

## ---------- Figure 4.8: cervix, blood, tumour ----------
safe("4.8", {
  bt <- readRDS("blood_tumour_models_07b.rds")
  mk <- function(r, tissue) data.frame(tissue = tissue, model = c("Guess average", "Elastic Net", "XGBoost"),
                                      mae = c(mean(r$mean_only), mean(r$en), mean(r$xgb)), sd = c(sd(r$mean_only), sd(r$en), sd(r$xgb)))
  df <- rbind(mk(pc, "Cervix (197 normal)"), mk(bt$blood, "Blood (656)"), mk(bt$tumour, "Cervical tumour (312)"))
  df$tissue <- factor(df$tissue, levels = c("Cervix (197 normal)", "Blood (656)", "Cervical tumour (312)"))
  df$model <- factor(df$model, levels = c("Guess average", "Elastic Net", "XGBoost"))
  p <- ggplot(df, aes(tissue, mae, fill = model)) + geom_col(position = position_dodge(0.8), width = 0.75) +
    geom_errorbar(aes(ymin = mae - sd, ymax = mae + sd), position = position_dodge(0.8), width = 0.2) +
    scale_fill_manual(values = c("Guess average" = col_base, "Elastic Net" = col_lin, "XGBoost" = col_non)) +
    labs(title = "Linear and interaction models tie in cervix and blood", subtitle = "Tumour tissue predicts age poorly",
         x = NULL, y = "Mean absolute error (years)", fill = NULL) + th
  save(p, "Figure_4_8_tissues.png")
})

## ---------- Figure 4.9: cross-tissue interaction similarity ----------
safe("4.9", {
  t7 <- readRDS("blood_tumour_interactions_07.rds")$tab
  t7$kind <- ifelse(grepl("^within", t7$comparison), "Within one dataset", "Between datasets")
  t7$comparison <- factor(t7$comparison, levels = rev(t7$comparison))
  p <- ggplot(t7, aes(comparison, spearman_raw, fill = kind)) + geom_col(width = 0.65) +
    geom_errorbar(aes(ymin = spearman_raw - sd_raw, ymax = spearman_raw + sd_raw), width = 0.2) + coord_flip() +
    scale_fill_manual(values = c("Within one dataset" = col_lin, "Between datasets" = col_non)) +
    labs(title = "Interaction patterns barely repeat, even within one dataset", subtitle = "Agreement of interaction strengths between independent subsets",
         x = NULL, y = "Spearman correlation", fill = NULL) + th
  save(p, "Figure_4_9_cross_tissue_similarity.png", 8, 4.8)
})

## ---------- Figure 4.10: pathway enrichment ----------
safe("4.10", {
  pe <- readRDS("pathway_enrichment_08.rds")[["all_300_age_assoc"]]
  top <- head(pe[order(pe$p.adjust), ], 12)
  p <- ggplot(top, aes(reorder(Description, -log10(p.adjust)), -log10(p.adjust))) + geom_col(fill = col_dark, width = 0.7) +
    geom_text(aes(label = Count), hjust = -0.3, size = 3.2) + geom_hline(yintercept = -log10(0.05), linetype = "dashed", colour = col_non) +
    coord_flip() + labs(title = "Pathways enriched among the 300 age-associated CpGs", subtitle = "GO biological process; numbers = genes; dashed line = FDR 0.05",
                        x = NULL, y = "-log10(FDR)") + th
  save(p, "Figure_4_10_pathway_enrichment.png", 9, 5.5)
})

## ---------- Figures 4.1 and 4.6 need the data (quick refits) ----------
safe("4.1 and 4.6", {
  source(file.path(d, "00_common.R"))
  set.seed(42); fo <- createFolds(yn, k = 5); pe <- px <- numeric(length(yn))
  for (f in fo) { tr <- setdiff(seq_along(yn), f); cp <- select_top(Mn[, tr], yn[tr])
    en <- fit_en(t(Mn[cp, tr]), yn[tr]); pe[f] <- as.numeric(predict(en, t(Mn[cp, f]), s = en$lambda.min))
    px[f] <- predict(fit_xgb(t(Mn[cp, tr]), yn[tr]), xgb.DMatrix(t(Mn[cp, f]))) }
  df <- rbind(data.frame(model = "Elastic Net", actual = yn, pred = pe), data.frame(model = "XGBoost", actual = yn, pred = px))
  lab <- data.frame(model = c("Elastic Net", "XGBoost"), txt = sprintf("MAE = %.2f years", c(mae(pe, yn), mae(px, yn))))
  p1 <- ggplot(df, aes(actual, pred, colour = model)) + geom_abline(linetype = "dashed", colour = "grey50") +
    geom_point(alpha = 0.6, size = 1.6) + facet_wrap(~ model) + geom_text(data = lab, aes(x = -Inf, y = Inf, label = txt), hjust = -0.1, vjust = 1.5, colour = "grey20", size = 3.6) +
    scale_colour_manual(values = c("Elastic Net" = col_lin, "XGBoost" = col_non), guide = "none") + coord_equal() +
    labs(title = "Predicted vs actual age (held-out samples)", subtitle = "197 normal cervical samples, 5-fold cross-validation; dashed line = perfect prediction",
         x = "Actual age (years)", y = "Predicted age (years)") + th
  save(p1, "Figure_4_1_predicted_vs_actual.png", 9, 5)

  set.seed(42); trl <- createMultiFolds(yn, k = 5, times = 2)
  ft <- lapply(trl, function(tr) { cpf <- select_top(Mn[, tr], yn[tr]); Xt <- t(Mn[cpf, tr]); mod <- fit_xgb(Xt, yn[tr])
    ct <- predict(mod, xgb.DMatrix(Xt), predcontrib = TRUE)[, seq_along(cpf)]; colnames(ct) <- cpf
    names(sort(colMeans(abs(ct)), decreasing = TRUE))[1:20] })
  fr <- sort(table(unlist(ft)), decreasing = TRUE); fr <- head(fr, 15)
  sd6 <- data.frame(cpg = names(fr), n = as.integer(fr)); sd6$lab <- lab_of(sd6$cpg)
  sd6$core <- ifelse(sd6$n >= 8, "Stable (8-10 of 10 folds)", "Less stable")
  p2 <- ggplot(sd6, aes(reorder(lab, n), n, fill = core)) + geom_col(width = 0.7) + coord_flip() +
    geom_hline(yintercept = 8, linetype = "dashed", colour = "grey50") + scale_y_continuous(breaks = 0:10, limits = c(0, 10)) +
    scale_fill_manual(values = c("Stable (8-10 of 10 folds)" = col_dark, "Less stable" = "#9DC3E6")) +
    labs(title = "How often each CpG is among the top 20 across folds", subtitle = "10 training folds (2 repeats of 5-fold cross-validation)",
         x = NULL, y = "Number of folds (out of 10)", fill = NULL) + th
  save(p2, "Figure_4_6_cpg_stability.png", 7.5, 5.5)
})
cat("\nDone. Figures are in", out, "\n")
