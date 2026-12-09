# 08_deltaTE_DESeq2_check.R
# Re-runs the deltaTE model with the original R DESeq2 on the count tables exported from the platform,
# as an independent check on the Python (PyDESeq2) runs in 04_deltaTE_sensitivity.py.
# Schemes: S1 as exported; S2 mitochondrial (mt-) genes excluded from size-factor estimation.
#
# Usage:  Rscript 08_deltaTE_DESeq2_check.R /path/to/eirnabio/deltaTE_main.zip  ../results
# Needs:  BiocManager::install("DESeq2")
# Writes: results/R_deltaTE_S1.csv, results/R_deltaTE_S2.csv, results/R_vs_python_concordance.txt
# Note:   written to the deltaTE protocol (Chothani et al. 2019); not run in the environment where it was written.

suppressPackageStartupMessages(library(DESeq2))
args <- commandArgs(trailingOnly = TRUE)
zipf <- if (length(args) >= 1) args[1] else "../../eirnabio/deltaTE_main.zip"
outd <- if (length(args) >= 2) args[2] else "../results"
dir.create(outd, showWarnings = FALSE)

read_member <- function(z, suffix) {
  m <- unzip(z, list = TRUE)$Name
  m <- m[endsWith(m, suffix) & !grepl("__MACOSX", m)][1]
  d <- read.csv(unz(z, m), check.names = FALSE, stringsAsFactors = FALSE)
  names(d) <- trimws(names(d))
  d
}
ribo <- read_member(zipf, "ribo_counts.csv")
rna  <- read_member(zipf, "rna_counts.csv")
info <- read_member(zipf, "deltate_sample_info.csv")
rownames(ribo) <- ribo$Gene; ribo$Gene <- NULL
rownames(rna)  <- rna$Gene;  rna$Gene  <- NULL
genes <- intersect(rownames(ribo), rownames(rna))
counts <- cbind(ribo[genes, ], rna[genes, ])
info$SampleID <- trimws(info$SampleID)
info <- info[match(colnames(counts), info$SampleID), ]
stopifnot(all(info$SampleID == colnames(counts)))
info$Condition <- factor(ifelse(grepl("Day5|_2$", info$Condition), "D5", "D0"), levels = c("D0", "D5"))
info$SeqType   <- factor(toupper(info$SeqType), levels = c("RNA", "RIBO"))
counts <- round(as.matrix(counts))
counts <- counts[rowSums(counts) > 0, ]

classify <- function(te, rb, rn) {
  sig <- function(x) !is.na(x$padj) & x$padj < 0.05
  t <- sig(te); r <- sig(rb); n <- sig(rn)
  sgn <- function(x) sign(x$log2FoldChange)
  cls <- rep("not_significant", nrow(te))
  cls[!t & r & n] <- "forwarded"
  cls[t & r & !n] <- "exclusive"
  cls[t & r & n & sgn(te) == sgn(rn)] <- "intensified"
  cls[(t & r & n & sgn(te) != sgn(rn)) | (t & !r & n)] <- "buffered"
  dir <- ifelse(cls %in% c("forwarded"), sgn(rn), sgn(te))
  ifelse(cls == "not_significant", cls, paste0(cls, ifelse(dir > 0, "_up", "_down")))
}

run_scheme <- function(control = NULL) {
  dds <- DESeqDataSetFromMatrix(counts, info, ~ Condition + SeqType + Condition:SeqType)
  dds <- if (is.null(control)) estimateSizeFactors(dds) else estimateSizeFactors(dds, controlGenes = which(rownames(dds) %in% control))
  dds <- DESeq(dds, quiet = TRUE)
  te <- as.data.frame(results(dds, name = "ConditionD5.SeqTypeRIBO"))
  ribo_i <- info$SeqType == "RIBO"; rna_i <- !ribo_i
  sub <- function(idx) {
    d <- DESeqDataSetFromMatrix(counts[, idx], info[idx, ], ~ Condition)
    sizeFactors(d) <- sizeFactors(dds)[idx]
    as.data.frame(results(DESeq(d, quiet = TRUE), name = "Condition_D5_vs_D0"))
  }
  rb <- sub(ribo_i); rn <- sub(rna_i)
  data.frame(Gene = rownames(te), log2FC_TE = te$log2FoldChange, padj_TE = te$padj,
             log2FC_Ribo = rb$log2FoldChange, padj_Ribo = rb$padj,
             log2FC_RNA = rn$log2FoldChange, padj_RNA = rn$padj,
             class = classify(te, rb, rn))
}

mt <- rownames(counts)[grepl("^MT-", toupper(rownames(counts)))]
s1 <- run_scheme(); write.csv(s1, file.path(outd, "R_deltaTE_S1.csv"), row.names = FALSE)
s2 <- run_scheme(setdiff(rownames(counts), mt)); write.csv(s2, file.path(outd, "R_deltaTE_S2.csv"), row.names = FALSE)

sink(file.path(outd, "R_vs_python_concordance.txt"))
cat("mt- genes:", length(mt), "\n\nR DESeq2, S1 classes\n"); print(table(s1$class))
cat("\nR DESeq2, S2 classes\n"); print(table(s2$class))
py <- file.path(outd, "deltaTE_local_S1.csv")
if (file.exists(py)) {
  p <- read.csv(py, stringsAsFactors = FALSE)
  gcol <- intersect(c("Gene", "gene", "X"), names(p))[1]
  m <- merge(s1, p, by.x = "Gene", by.y = gcol)
  if ("class" %in% names(m) || "class.y" %in% names(m)) {
    norm <- function(v) sub("not_significant", "not significant", gsub("_", " ", v)); a <- norm(m$class.x); b <- norm(if ("class.y" %in% names(m)) m$class.y else m$class)
    cat("\nGenes compared:", nrow(m), " same class:", round(100 * mean(a == b), 1), "%\n")
  }
}
sink()
cat("done\n")
