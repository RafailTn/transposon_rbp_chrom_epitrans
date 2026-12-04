#!/usr/bin/env Rscript
# Chromatin retention per (subfamily, orientation, context), under both
# normalisations from 10_context.py.
#
# Same model as 07_deseq2.R (~ fraction, Takara chromatin vs cytoplasm, 10-read
# floor, sense and antisense fitted separately), with two changes:
#
#   * fitted separately per genomic context as well (utr3/exon/exon_flank/intron
#     x same/opp, intergenic, plus 'all' = contexts pooled), so a context's baseline cannot
#     set the dispersion prior for another -- the same reason 07 splits by
#     orientation;
#   * size factors are FIXED from size_factors.tsv rather than re-estimated per
#     subset. Re-estimating inside a subset would make every context
#     compositional on its own and erase exactly the between-context shift
#     this split exists to show. Both 'te' and 'gene' factors are reported.
#
# For intron_* contexts, delta_vs_intron = log2FC(TE) - log2FC(baseline), where
# the baseline is a pooled intron row fitted IN THE SAME MODEL, so it gets a
# standard error and delta gets a Wald test (delta_se, delta_p, delta_padj; BH
# within each model). The baseline matches the read channel:
#
#   host-strand channel   (sense of intron_same, antisense of intron_opp)
#       -> 'intron'       host-intron fragments on the host strand
#   host-opposite channel (sense of intron_opp, antisense of intron_same)
#       -> 'intron_anti'  fragments antisense to host introns, away from
#                         opposite-strand genes (08/09)
#
# Earlier versions subtracted the host-strand ratio from every channel, which
# compared host-opposite reads with host pre-mRNA.
#
# READ THIS BEFORE QUOTING delta. The baseline pools ALL introns genome-wide, so
# it is dominated by highly expressed genes; it is not matched to the genes that
# host a given subfamily. L1 sits in long, lowly expressed genes and Alu in
# short, highly expressed ones, so this baseline alone moves L1 up and Alu down.
# The per-gene test (17/18, own-gene introns, unique reads) is the matched
# measurement; delta here is descriptive. Context labels for multimapping reads
# are random (see 05): read context results from the unique arm
# (results[/<CELL>]/unique/, from work/counts_unique).
#
# Usage: Rscript 11_context_deseq2.R [results_dir]

args <- commandArgs(trailingOnly = TRUE)
# Project root = the parent of src/, wherever this is run from.
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), ".."))
# CELL (default K562) picks the libraries; results/ for K562, results/<CELL>/ otherwise.
cell <- Sys.getenv("CELL", "K562")
res_dir <- if (length(args) >= 1) args[1] else
  if (cell == "K562") file.path(root, "results") else file.path(root, "results", cell)
suppressPackageStartupMessages(library(DESeq2))

tab <- read.delim(file.path(res_dir, "context_counts.tsv"), check.names = FALSE)
sf <- read.delim(file.path(res_dir, "size_factors.tsv"), row.names = 1)
# 2 + 2 is the design; one library per fraction (MCF7) gets point estimates
# under the same fixed size factors, with lfcSE/pvalue/padj NA (no dispersion
# from n = 1), so its summary has med_lfc / med_delta_intron but no up/down.
count_cols <- intersect(paste0(cell, c("_chr_Takara_rep1", "_chr_Takara_rep2",
                                   "_cyto_Takara_rep1", "_cyto_Takara_rep2")), colnames(tab))
fraction <- factor(ifelse(grepl("_chr_", count_cols), "chromatin", "cytoplasm"),
                   levels = c("cytoplasm", "chromatin"))
if (nlevels(droplevels(fraction)) < 2) stop("need Takara chromatin and cytoplasm columns for ", cell)
single <- any(table(fraction) < 2)
if (single) cat("one library per fraction: point estimates, no p-values\n")
coldata <- data.frame(fraction = fraction, row.names = count_cols)

pooled <- aggregate(tab[, count_cols], tab[, c("subfamily", "orientation", "family")], sum)
pooled$context <- "all"
tab <- rbind(tab[, c("subfamily", "orientation", "context", "family", count_cols)],
             pooled[, c("subfamily", "orientation", "context", "family", count_cols)])

# Which intron baseline matches a (context, orientation) read channel.
baseline_of <- function(ctx, orient) {
  if (!startsWith(ctx, "intron")) return(NA_character_)
  host_strand <- (ctx == "intron_same") == (orient == "sense")
  if (host_strand) "intron" else "intron_anti"
}
BROW <- "__intron_baseline__"

out <- list()
for (norm in c("te", "gene")) {
  s <- sf[count_cols, paste0("sf_", norm)]
  for (b in c("intron", "intron_anti")) {
    ni <- sf[count_cols, b] / s
    cat(sprintf("[%s] %s log2(chromatin/cytoplasm) = %.3f\n", norm, b,
                log2(mean(ni[fraction == "chromatin"]) / mean(ni[fraction == "cytoplasm"]))))
  }
  for (orient in c("sense", "antisense")) {
    for (ctx in unique(tab$context)) {
      sub <- tab[tab$orientation == orient & tab$context == ctx, , drop = FALSE]
      mat <- as.matrix(sub[, count_cols])
      rownames(mat) <- sub$subfamily
      mode(mat) <- "integer"
      keep <- rowSums(mat) >= 10
      if (sum(keep) < 2) next
      mat <- mat[keep, , drop = FALSE]
      base <- baseline_of(ctx, orient)
      if (!is.na(base)) {
        brow <- matrix(as.integer(sf[count_cols, base]), nrow = 1,
                       dimnames = list(BROW, count_cols))
        mat <- rbind(mat, brow)
      }
      if (single) {
        nm <- sweep(mat, 2, s, "/")
        chr <- rowMeans(nm[, fraction == "chromatin", drop = FALSE])
        cyt <- rowMeans(nm[, fraction == "cytoplasm", drop = FALSE])
        df <- data.frame(baseMean = rowMeans(nm), log2FoldChange = log2((chr + 0.5) / (cyt + 0.5)),
                         lfcSE = NA_real_, pvalue = NA_real_, padj = NA_real_,
                         row.names = rownames(mat))
      } else {
        dds <- DESeqDataSetFromMatrix(mat, coldata, ~ fraction)
        sizeFactors(dds) <- s
        dds <- DESeq(dds, quiet = TRUE, fitType = if (nrow(mat) < 30) "mean" else "parametric")
        df <- as.data.frame(results(dds, contrast = c("fraction", "chromatin", "cytoplasm")))
      }
      df$baseline <- base
      df$baseline_lfc <- NA_real_
      df$delta_vs_intron <- NA_real_
      df$delta_se <- NA_real_
      df$delta_p <- NA_real_
      df$delta_padj <- NA_real_
      if (!is.na(base)) {
        b <- df[BROW, ]
        df <- df[rownames(df) != BROW, , drop = FALSE]
        df$baseline_lfc <- b$log2FoldChange
        df$delta_vs_intron <- df$log2FoldChange - b$log2FoldChange
        if (!single) {
          df$delta_se <- sqrt(df$lfcSE^2 + b$lfcSE^2)
          z <- df$delta_vs_intron / df$delta_se
          df$delta_p <- 2 * pnorm(-abs(z))
          df$delta_padj <- p.adjust(df$delta_p, "BH")
        }
      }
      df$subfamily <- rownames(df)
      df$family <- sub$family[match(df$subfamily, sub$subfamily)]
      df$orientation <- orient
      df$context <- ctx
      df$norm <- norm
      out[[length(out) + 1]] <- df
    }
  }
}

res <- do.call(rbind, out)
cols <- c("norm", "context", "orientation", "subfamily", "family", "baseMean",
          "log2FoldChange", "lfcSE", "pvalue", "padj", "baseline", "baseline_lfc",
          "delta_vs_intron", "delta_se", "delta_p", "delta_padj")
res <- res[order(res$norm, res$context, res$orientation, -res$log2FoldChange), cols]
outfile <- file.path(res_dir, "chromatin_retention_context.tsv")
write.table(res, outfile, sep = "\t", quote = FALSE, row.names = FALSE)
cat("wrote ", outfile, "\n\n", sep = "")

# Family-level summary: median log2FC and significant up/down, per cell.
sig <- !is.na(res$padj) & res$padj < 0.05
dsig <- !is.na(res$delta_padj) & res$delta_padj < 0.05
cells <- split(seq_len(nrow(res)), res[, c("norm", "context", "orientation", "family")], drop = TRUE)
summ <- do.call(rbind, lapply(cells, function(i) {
  r <- res[i[1], ]
  data.frame(norm = r$norm, family = r$family, orientation = r$orientation,
             context = r$context, n = length(i),
             up = if (single) NA else sum(sig[i] & res$log2FoldChange[i] > 0),
             down = if (single) NA else sum(sig[i] & res$log2FoldChange[i] < 0),
             med_lfc = round(median(res$log2FoldChange[i]), 2),
             med_delta_intron = round(median(res$delta_vs_intron[i]), 2),
             delta_up = if (single) NA else sum(dsig[i] & res$delta_vs_intron[i] > 0),
             delta_down = if (single) NA else sum(dsig[i] & res$delta_vs_intron[i] < 0))
}))
summ <- summ[order(summ$norm, summ$family, summ$orientation, summ$context), ]
write.table(summ, file.path(res_dir, "chromatin_retention_context_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summ, row.names = FALSE)
