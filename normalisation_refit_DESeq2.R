#!/usr/bin/env Rscript
# Refit the translational-efficiency interaction model with two normalisations
# (S8 Table, sheet a): DESeq2 median-of-ratios size factors, as used by deltaTE,
# and size factors proportional to total counts per library.
#
# Inputs: two count matrices (genes in rows, first column = gene name) with columns
#   ribo: Day0_rep1_rpf Day0_rep2_rpf Day5_rep1_rpf Day5_rep2_rpf
#   rna : Day0_rep1_rna Day0_rep2_rna Day5_rep1_rna Day5_rep2_rna
# Usage: Rscript normalisation_refit_DESeq2.R ribo_counts.csv rna_counts.csv out.csv
# Requires the Bioconductor package DESeq2.

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
ribo <- read.csv(args[1], row.names = 1, check.names = FALSE)
rna  <- read.csv(args[2], row.names = 1, check.names = FALSE)
genes <- intersect(rownames(ribo), rownames(rna))
cts <- round(as.matrix(cbind(ribo[genes, ], rna[genes, ])))
coldata <- data.frame(
  row.names = colnames(cts),
  Condition = factor(rep(c("Day0", "Day0", "Day5", "Day5"), 2), levels = c("Day0", "Day5")),
  SeqType   = factor(rep(c("RIBO", "RNA"), each = 4), levels = c("RNA", "RIBO")))

fit <- function(size_factors = NULL) {
  dds <- DESeqDataSetFromMatrix(cts, coldata, ~ Condition + SeqType + Condition:SeqType)
  if (!is.null(size_factors)) sizeFactors(dds) <- size_factors
  dds <- DESeq(dds, quiet = TRUE)
  res <- results(dds, name = "ConditionDay5.SeqTypeRIBO")
  list(res = res, sf = sizeFactors(dds))
}
mor <- fit()
lib <- colSums(cts)
tot <- fit(lib / exp(mean(log(lib))))

cat("Size factors\n"); print(round(rbind(median_of_ratios = mor$sf, total_reads = tot$sf), 3))

out <- data.frame(gene = genes,
                  lfc_te = mor$res$log2FoldChange, padj_te = mor$res$padj,
                  lfc_te_totalnorm = tot$res$log2FoldChange, padj_te_totalnorm = tot$res$padj)
write.csv(out, args[3], row.names = FALSE)
sel <- out[toupper(out$gene) %in% c("ATP2A2", "ACTC1", "HAND2", "SMARCD3"), ]
print(sel, row.names = FALSE)
