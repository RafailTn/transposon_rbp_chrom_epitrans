#!/usr/bin/env Rscript
# Negative-binomial test for chromatin retention, per (subfamily, orientation).
#
# 06_enrich_chrrna.py stops at effect sizes on purpose. This supplies the p-value.
# 2 vs 2 replicates over a few hundred count features is exactly what DESeq2's
# dispersion shrinkage is for; a Poisson or chi-square test on pooled counts would
# treat between-replicate variance as zero and manufacture significance.
#
# Sense and antisense are tested in ONE model with orientation as a covariate is
# NOT what happens here -- they are fitted separately, because the antisense
# compartment has a different baseline (see the mintseq tree, where the antisense
# background median sat 1.4 log2 units below sense). Pooling them would let the
# sense baseline set the dispersion prior for antisense.
#
# DESeq2 comes from the deps_chrrna env.
#
# Usage: Rscript 07_deseq2.R [results_dir]

args <- commandArgs(trailingOnly = TRUE)
# Project root = the parent of src/, wherever this is run from.
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
# CELL (default K562) picks the libraries; results/ for K562, results/<CELL>/ otherwise.
cell <- Sys.getenv("CELL", "K562")
res_dir <- if (length(args) >= 1) args[1] else
  if (cell == "K562") file.path(root, "results") else file.path(root, "results", cell)
infile <- file.path(res_dir, "subfamily_counts.tsv")

if (!file.exists(infile)) {
  stop("missing ", infile, " -- run 06_enrich_chrrna.py first")
}
if (!requireNamespace("DESeq2", quietly = TRUE)) {
  stop("DESeq2 not installed -- use the deps_chrrna env (cd deps_chrrna && pixi install)")
}
suppressPackageStartupMessages(library(DESeq2))

tab <- read.delim(infile, check.names = FALSE)
# 2 + 2 Takara libraries is the design. A line with one library per fraction
# (MCF7) gets point estimates only: same size factors, log2FC of normalised
# counts, lfcSE/pvalue/padj NA -- DESeq2 cannot estimate dispersion from n = 1.
count_cols <- intersect(paste0(cell, c("_chr_Takara_rep1", "_chr_Takara_rep2",
                                   "_cyto_Takara_rep1", "_cyto_Takara_rep2")), colnames(tab))
frac <- ifelse(grepl("_chr_", count_cols), "chromatin", "cytoplasm")
if (!all(c("chromatin", "cytoplasm") %in% frac)) stop("need Takara chromatin and cytoplasm columns for ", cell)
single <- any(table(frac) < 2)
if (single) cat("one library per fraction: point estimates, no p-values\n")

coldata <- data.frame(
  fraction = factor(frac, levels = c("cytoplasm", "chromatin")),
  row.names = count_cols
)

# n = 1 per fraction: log2 ratio of normalised counts (0.5 pseudocount), as a
# DESeq2-shaped data frame with no test.
point_lfc <- function(mat, sfs, fraction) {
  nm <- sweep(mat, 2, sfs, "/")
  chr <- rowMeans(nm[, fraction == "chromatin", drop = FALSE])
  cyt <- rowMeans(nm[, fraction == "cytoplasm", drop = FALSE])
  data.frame(baseMean = rowMeans(nm), log2FoldChange = log2((chr + 0.5) / (cyt + 0.5)),
             lfcSE = NA_real_, stat = NA_real_, pvalue = NA_real_, padj = NA_real_,
             row.names = rownames(mat))
}

out <- list()
for (orient in c("sense", "antisense")) {
  sub <- tab[tab$orientation == orient, , drop = FALSE]
  mat <- as.matrix(sub[, count_cols])
  rownames(mat) <- sub$subfamily
  mode(mat) <- "integer"

  # Drop categories with essentially no signal; they only inflate the BH
  # denominator. 10 reads summed across the 4 libraries is a floor, not a filter
  # on effect size.
  keep <- rowSums(mat) >= 10
  cat(sprintf("%s: %d of %d subfamilies pass the 10-read floor\n",
              orient, sum(keep), nrow(mat)))
  mat <- mat[keep, , drop = FALSE]
  if (nrow(mat) < 2) next

  dds <- DESeqDataSetFromMatrix(mat, coldata, ~ fraction)
  if (single) {
    dds <- estimateSizeFactors(dds)
    df <- point_lfc(mat, sizeFactors(dds), coldata$fraction)
  } else {
    dds <- DESeq(dds, quiet = TRUE)
    r <- results(dds, contrast = c("fraction", "chromatin", "cytoplasm"))
    df <- as.data.frame(r)
  }
  df$subfamily <- rownames(df)
  df$orientation <- orient
  df$family <- sub$family[match(df$subfamily, sub$subfamily)]
  out[[orient]] <- df
}

res <- do.call(rbind, out)
res <- res[order(-res$log2FoldChange), ]
cols <- c("subfamily", "orientation", "family", "baseMean",
          "log2FoldChange", "lfcSE", "pvalue", "padj")
res <- res[, cols]

outfile <- file.path(res_dir, "chromatin_retention_deseq2.tsv")
write.table(res, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote ", outfile, "\n", sep = "")

sig <- subset(res, !is.na(padj) & padj < 0.05 & log2FoldChange > 0)
cat(sprintf("\n%d categories chromatin-retained at padj < 0.05\n", nrow(sig)))
print(utils::head(sig, 15), row.names = FALSE)
