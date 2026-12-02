#!/usr/bin/env Rscript
# Normalisation sensitivity of TE calls (Fig 3c,d; S8 Table) and tests linking
# 5' leader ribosome shifts to translational efficiency (Fig 6a).
# Base R only.
#
# Usage: Rscript offset_and_leader_tests.R <results_scripts folder> <output folder>

args <- commandArgs(trailingOnly = TRUE)
res <- if (length(args) >= 1) args[1] else "results_scripts"
out <- if (length(args) >= 2) args[2] else "stats_out_R"
dir.create(out, showWarnings = FALSE, recursive = TRUE)
tab <- file.path(res, "R_run2", "tables")

g <- read.csv(file.path(tab, "TableS1_all_genes_deltaTE_classes.csv"))
mito <- grepl("^MT-", g$gene)
t <- g[!is.na(g$padj_te), ]
t$SE <- t$lfc_te / t$stat_te

# A uniform offset delta on log2 dTE moves from median-of-ratios (0) to
# total-read normalisation (1.47). Calls are retained if still BH FDR < 0.05
# with the same sign.
retained <- function(delta) {
  z <- (t$lfc_te + delta) / t$SE
  q <- p.adjust(2 * pnorm(-abs(z)), method = "BH")
  q < 0.05 & sign(t$lfc_te + delta) == sign(t$lfc_te)
}
offsets <- round(seq(0, 1.47, by = 0.01), 2)
K <- sapply(offsets, retained)            # genes x offsets
classes <- c("buffered_up", "buffered_down", "exclusive_up", "exclusive_down",
             "intensified_up", "intensified_down")
nuc <- !grepl("^MT-", t$gene)
curve <- t(sapply(classes, function(cl) {
  m <- t$class == cl & nuc
  100 * colSums(K[m, , drop = FALSE]) / sum(m)
}))
colnames(curve) <- sprintf("%.2f", offsets)
write.csv(curve, file.path(out, "offset_retention_by_class.csv"))

lost_at <- apply(K, 1, function(k) if (!k[1] || all(k)) NA else offsets[which(!k)[1]])
s8 <- data.frame(gene = t$gene, class = t$class, lfc_te = t$lfc_te, padj_te = t$padj_te,
                 SE = t$SE, retained_at_1.47 = K[, ncol(K)] & K[, 1],
                 offset_at_which_call_lost = lost_at)[nuc, ]
write.csv(s8, file.path(out, "S8b_offset_sensitivity.csv"), row.names = FALSE)

cat("== Calls retained under total-read normalisation ==\n")
for (cl in classes) {
  m <- t$class == cl & nuc
  cat(sprintf("%-17s %4d of %4d (%.0f%%)\n", cl, sum(K[m, ncol(K)]), sum(m), 100 * mean(K[m, ncol(K)])))
}
for (gn in c("SMARCD3", "HAND2", "JPH2", "LOXL1", "ATF5", "ACTC1", "ATP2A2")) {
  i <- which(t$gene == gn)
  cat(sprintf("%-8s log2 dTE %+.2f; call lost at offset %s\n", gn, t$lfc_te[i],
              ifelse(is.na(lost_at[i]), "not lost", sprintf("%.2f", lost_at[i]))))
}

# Fig 3c
png(file.path(out, "Fig3c_offset_retention.png"), width = 1800, height = 1200, res = 300)
cols <- c("#C9A227", "#7A5C00", "#D55E00", "#F4A582", "#6A3D9A", "#C2A5CF")
matplot(offsets, t(curve), type = "l", lty = 1, lwd = 2, col = cols, ylim = c(0, 100),
        xlab = "Offset added to log2 dTE (0 = median-of-ratios; 1.47 = total-read)",
        ylab = "Calls retained at FDR < 0.05 (%)")
legend("bottomleft", legend = classes, col = cols, lwd = 2, bty = "n", cex = 0.7)
dev.off()

# Leader shifts versus TE (Fig 6a)
lead <- read.csv(file.path(tab, "TableS7a_leader_ribo_vs_rna_with_class.csv"))
lead$translational <- as.logical(lead$translational)
lead$lfc_te <- g$lfc_te[match(lead$Gene, g$gene)]
tl <- lead[lead$translational, ]
to_leader <- na.omit(tl$lfc_te[tl$direction == "towards leader"])
to_cds <- na.omit(tl$lfc_te[tl$direction == "towards CDS"])
mw <- wilcox.test(to_leader, to_cds, alternative = "two.sided", exact = FALSE)
cat(sprintf("\nTowards leader n = %d (median %.2f); towards CDS n = %d (median %.2f); Mann-Whitney P = %.2e\n",
            length(to_leader), median(to_leader), length(to_cds), median(to_cds), mw$p.value))
tec <- tl[grepl("exclusive|intensified|buffered", tl$class), ]
tab2 <- table(direction = tec$direction, down = grepl("down$", tec$class))
print(tab2)
m2 <- tab2[c("towards leader", "towards CDS"), c("TRUE", "FALSE")]
ft <- fisher.test(m2)
or_sample <- (m2[1, 1] * m2[2, 2]) / (m2[1, 2] * m2[2, 1])
cat(sprintf("Fisher's exact test: sample odds ratio %.1f (conditional MLE %.1f), P = %.3f\n",
            or_sample, ft$estimate, ft$p.value))
