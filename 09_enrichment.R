# 09_enrichment.R
# Gene Ontology (biological process) over-representation for the robust-core genes of each
# translational class and for the host genes of called uORFs, against all genes tested in deltaTE.
#
# Usage:  Rscript 09_enrichment.R ../results
# Needs:  BiocManager::install(c("clusterProfiler", "org.Mm.eg.db"))
# Writes: results/GO_<set>.csv and figures/S5_Fig_GO.pdf (only sets with any term at q < 0.05)
# Note:   not run in the environment where it was written. Gene symbols in the exports are upper case;
#         they are converted to mouse capitalisation (Jph2) before mapping.

suppressPackageStartupMessages({ library(clusterProfiler); library(org.Mm.eg.db); library(ggplot2) })
args <- commandArgs(trailingOnly = TRUE)
resd <- if (length(args) >= 1) args[1] else "../results"
figd <- file.path(dirname(resd), "figures")
mouse <- function(x) paste0(toupper(substr(x, 1, 1)), tolower(substring(x, 2)))

core <- read.csv(file.path(resd, "robust_core_genes.csv"), stringsAsFactors = FALSE)
names(core)[1] <- "Gene"
universe_f <- file.path(resd, "deltaTE_local_S1.csv")
universe <- if (file.exists(universe_f)) mouse(read.csv(universe_f, stringsAsFactors = FALSE)[[1]]) else NULL

sets <- split(mouse(core$Gene), sub("_(up|down)$", "", core$class))
host_f <- file.path(resd, "uorf_host_genes.csv")
if (file.exists(host_f)) sets$uORF_hosts <- unique(mouse(read.csv(host_f, stringsAsFactors = FALSE)$Gene))

res <- list()
for (s in names(sets)) {
  if (length(sets[[s]]) < 10) { message(s, ": fewer than 10 genes, skipped"); next }
  ego <- enrichGO(sets[[s]], OrgDb = org.Mm.eg.db, keyType = "SYMBOL", ont = "BP",
                  universe = universe, pvalueCutoff = 0.05, qvalueCutoff = 0.05, minGSSize = 15, maxGSSize = 500)
  df <- as.data.frame(ego)
  write.csv(df, file.path(resd, paste0("GO_", s, ".csv")), row.names = FALSE)
  message(s, ": ", nrow(df), " terms at q < 0.05")
  if (nrow(df) > 0) res[[s]] <- ego
}
if (length(res)) {
  pdf(file.path(figd, "S5_Fig_GO.pdf"), width = 7.2, height = 2.6 * length(res))
  for (s in names(res)) print(dotplot(res[[s]], showCategory = 10, title = s) +
                                theme(text = element_text(size = 8)))
  dev.off()
}
