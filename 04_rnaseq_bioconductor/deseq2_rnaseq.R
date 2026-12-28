# The same comparison again, with a second method.
#
# Part 4 used limma-trend. This repeats it with DESeq2, which models counts
# with a negative binomial distribution instead of transforming them first.
# Two methods that disagree would mean the result depends on the analyst; two
# that agree mean it is in the data. That check is the point of this script.
#
# Caveat, stated plainly: GEO supplies this series as a file named
# "Normalized_counts". Its values are integers, so DESeq2 will accept them,
# but DESeq2 is designed for raw counts and does its own normalisation. The
# agreement reported below should be read with that in mind.
#
# Tools: R, Bioconductor (DESeq2), NCBI GEO

suppressPackageStartupMessages({
  library(DESeq2)
})

counts <- as.matrix(read.csv("data/counts_matrix.csv", row.names = 1))
mode(counts) <- "integer"

group <- factor(c(rep("NC", 3), rep("T", 3), rep("L", 3)), levels = c("NC", "T", "L"))
coldata <- data.frame(group, row.names = colnames(counts))

cat("Counts matrix:", nrow(counts), "genes x", ncol(counts), "samples\n")
cat("Groups:", paste(levels(group), collapse = ", "), "\n\n")

keep <- rowSums(counts >= 10) >= 3
cat("Genes kept after filtering (>=10 counts in >=3 samples):", sum(keep), "\n\n")

dds <- DESeqDataSetFromMatrix(counts[keep, ], coldata, design = ~ group)
dds <- DESeq(dds, quiet = TRUE)

summarise <- function(contrast, label) {
  res <- results(dds, contrast = contrast, alpha = 0.05)
  res <- res[!is.na(res$padj), ]
  up <- sum(res$padj < 0.05 & res$log2FoldChange > 1)
  dn <- sum(res$padj < 0.05 & res$log2FoldChange < -1)
  cat(label, "\n")
  cat("  tested:", nrow(res), " up:", up, " down:", dn, "\n")
  ord <- res[order(res$padj), ]
  cat("  strongest genes:\n")
  top <- head(rownames(ord), 8)
  for (g in top) {
    cat(sprintf("    %-10s log2FC %7.2f   padj %.3g\n",
                g, ord[g, "log2FoldChange"], ord[g, "padj"]))
  }
  cat("\n")
  write.csv(as.data.frame(ord), paste0("deseq2_", label, ".csv"))
  res
}

res_T <- summarise(c("group", "T", "NC"), "T_vs_NC")
res_L <- summarise(c("group", "L", "NC"), "L_vs_NC")

# Does DESeq2 agree with limma?
compare <- function(deseq_res, limma_file, label) {
  lim <- read.csv(limma_file, row.names = 1)
  common <- intersect(rownames(deseq_res), rownames(lim))
  d <- deseq_res[common, ]
  l <- lim[common, ]
  r <- cor(d$log2FoldChange, l$logFC, use = "complete.obs")
  d_sig <- common[which(d$padj < 0.05 & abs(d$log2FoldChange) > 1)]
  l_sig <- common[which(l$adj.P.Val < 0.05 & abs(l$logFC) > 1)]
  both <- intersect(d_sig, l_sig)
  cat("Agreement with limma,", label, "\n")
  cat("  genes in both analyses:", length(common), "\n")
  cat(sprintf("  correlation of log2 fold-changes: %.3f\n", r))
  cat("  significant in DESeq2:", length(d_sig),
      " in limma:", length(l_sig),
      " in both:", length(both), "\n")
  cat(sprintf("  overlap: %.1f%% of the smaller set\n\n",
              100 * length(both) / min(length(d_sig), length(l_sig))))
}

compare(res_T, "deg_T_vs_NC.csv", "T vs NC")
compare(res_L, "deg_L_vs_NC.csv", "L vs NC")

cat("Reading of the result\n")
cat("  Where two methods built on different assumptions pick out the same\n")
cat("  genes, the finding belongs to the bacteria and not to the software.\n")
cat("  That is the only reason to run the comparison twice.\n")
