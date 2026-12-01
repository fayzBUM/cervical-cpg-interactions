# 08_pathway_enrichment.R -- exploratory gene-ontology enrichment on the NEW (215-sample) results.
# Needs final_top_pairs_215.csv from 05. Packages (Bioconductor): clusterProfiler, org.Hs.eg.db.
#   if (!require("BiocManager")) install.packages("BiocManager"); BiocManager::install(c("clusterProfiler", "org.Hs.eg.db"))
source("00_common.R")   # run from the folder that holds the scripts and data files
suppressPackageStartupMessages({ library(clusterProfiler); library(org.Hs.eg.db) })

cp <- select_top(Mn, yn); Xall <- t(Mn[cp, ]); p <- ncol(Xall)
final <- fit_xgb(Xall, yn)
ct <- predict(final, xgb.DMatrix(Xall), predcontrib = TRUE)[, 1:p]; colnames(ct) <- cp
imp <- sort(colMeans(abs(ct)), decreasing = TRUE)
pairs <- read.csv("final_top_pairs_215.csv", stringsAsFactors = FALSE)

gpl <- Table(GEOquery::getGEO("GPL8490"))
c_gene <- grep("symbol|gene_sym|^gene$", colnames(gpl), ignore.case = TRUE, value = TRUE)[1]
ann <- data.frame(CpG = gpl$ID, gene = as.character(gpl[[c_gene]]), stringsAsFactors = FALSE); ann <- ann[!is.na(ann$gene) & ann$gene != "", ]
genes_of <- function(cpgs) unique(ann$gene[ann$CpG %in% cpgs])
to_entrez <- function(sym) { m <- suppressMessages(suppressWarnings(bitr(sym, fromType = "ALIAS", toType = "ENTREZID", OrgDb = org.Hs.eg.db)))
  unique(m$ENTREZID) }
sets <- list(
  main_effect_top30   = genes_of(names(imp)[1:30]),
  interaction_top50   = genes_of(unique(c(pairs$CpG1[1:50], pairs$CpG2[1:50]))),
  all_300_age_assoc   = genes_of(cp))
universe_300  <- to_entrez(genes_of(cp))                     # background for sets drawn FROM the 300 candidates
universe_all  <- to_entrez(unique(ann$gene))                 # background for the 300 vs the whole array
cat("Gene counts (symbols):", sapply(sets, length), "\n")
cat("Overlap main-effect vs interaction genes:", length(intersect(sets$main_effect_top30, sets$interaction_top50)), "\n")
res_all <- list()
for (nm in names(sets)) {
  ent <- to_entrez(sets[[nm]]); uni <- if (nm == "all_300_age_assoc") universe_all else universe_300
  cat("\n=====", nm, ": mapped", length(ent), "of", length(sets[[nm]]), "genes; universe", length(uni), "=====\n")
  eg <- try(enrichGO(gene = ent, universe = uni, OrgDb = org.Hs.eg.db, keyType = "ENTREZID", ont = "BP", pAdjustMethod = "BH",
                     pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 5, maxGSSize = 500, readable = TRUE), silent = TRUE)
  if (inherits(eg, "try-error") || is.null(eg) || nrow(as.data.frame(eg)) == 0) { cat("No terms returned\n"); next }
  d <- as.data.frame(eg); d <- d[order(d$p.adjust), ]
  cat("Terms with FDR < 0.05:", sum(d$p.adjust < 0.05), "| nominal p < 0.05:", sum(d$pvalue < 0.05), "\n")
  print(head(d[, c("Description", "Count", "pvalue", "p.adjust")], 8), row.names = FALSE); res_all[[nm]] <- d
}
saveRDS(res_all, "pathway_enrichment_08.rds")
cat("\nExploratory only: small gene sets and a 27K array. Report FDR-significant terms if any; otherwise state that none were found.\n")
