# 04_genomic_context.R -- where do the interacting CpGs sit? (needs ablation_215.rds from step 03)
source("00_common.R")   # run from the folder that holds the scripts and data files
ab <- readRDS("ablation_215.rds")
stab <- ab$stability
min_folds <- 3                                    # pair must be in the top set in >= this many folds
keys <- names(stab)[stab >= min_folds]
if (length(keys) < 5) { keys <- names(head(stab, 20)); message("Few stable pairs; using the 20 most frequent.") }
pairs <- do.call(rbind, strsplit(keys, " ")); colnames(pairs) <- c("a", "b")

# 27K platform annotation from GEO (GPL8490). CHECK the column names printed below.
gpl <- Table(getGEO("GPL8490")); cat("Annotation columns:\n"); print(colnames(gpl))
col <- function(pat) { m <- grep(pat, colnames(gpl), ignore.case = TRUE, value = TRUE); if (!length(m)) NA else m[1] }
c_id <- "ID"; c_chr <- col("^chr"); c_pos <- col("mapinfo|coordinate|position"); c_gene <- col("symbol|gene_sym|^gene$")
c_cgi <- col("island|cpg_isl|relation")
cat("Using:", c_chr, c_pos, c_gene, c_cgi, "\n")
if (is.na(c_chr) || is.na(c_pos)) stop("Set c_chr / c_pos by hand from the column list above.")
ann <- data.frame(id = gpl[[c_id]], chr = as.character(gpl[[c_chr]]), pos = suppressWarnings(as.numeric(gpl[[c_pos]])),
                  gene = if (!is.na(c_gene)) as.character(gpl[[c_gene]]) else NA, stringsAsFactors = FALSE)
rownames(ann) <- ann$id

metric <- function(a, b) {
  A <- ann[a, ]; B <- ann[b, ]
  same_chr <- A$chr == B$chr
  dist <- ifelse(same_chr, abs(A$pos - B$pos), NA)
  same_gene <- !is.na(A$gene) & A$gene != "" & A$gene == B$gene
  c(prop_same_chr = mean(same_chr, na.rm = TRUE), median_log10_dist = median(log10(dist + 1), na.rm = TRUE),
    prop_same_gene = mean(same_gene, na.rm = TRUE))
}
obs <- metric(pairs[, "a"], pairs[, "b"])

# null: random pairs drawn from the same 300-CpG candidate pool (CpGs selected on all 215 samples)
pool <- select_top(Mn, yn)
set.seed(42); B <- 5000
null <- t(replicate(B, { s <- sample(pool, 2 * nrow(pairs)); metric(s[1:nrow(pairs)], s[(nrow(pairs) + 1):(2 * nrow(pairs))]) }))
res <- data.frame(metric = names(obs), observed = round(obs, 3), null_mean = round(colMeans(null, na.rm = TRUE), 3),
                  p_greater = sapply(seq_along(obs), function(i) mean(null[, i] >= obs[i], na.rm = TRUE)),
                  p_smaller = sapply(seq_along(obs), function(i) mean(null[, i] <= obs[i], na.rm = TRUE)))
cat("\n== Genomic context of stable interacting pairs vs random pairs from the same pool ==\n"); print(res)
cat("Pairs analysed:", nrow(pairs), "(small numbers: treat as exploratory)\n")
write.csv(cbind(pairs, ann[pairs[, "a"], c("chr", "pos", "gene")], ann[pairs[, "b"], c("chr", "pos", "gene")]), "pairs_context.csv", row.names = FALSE)
write.csv(res, "genomic_context_summary.csv", row.names = FALSE)
