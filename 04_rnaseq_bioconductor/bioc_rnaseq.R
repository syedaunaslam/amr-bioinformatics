# ---------------------------------------------------------------
# Which genes does Escherichia coli switch on when it survives a
# sub-lethal dose of an antibacterial agent?
#
# Sub-lethal exposure matters for resistance: a dose that does not kill
# gives the bacterium both the pressure and the opportunity to adapt.
#
# Data : GEO series GSE327881 - E. coli MG1655 exposed to sub-lethal
#        engineered endolysin LNT113, RNA-seq, 3 groups x 3 replicates
# Tools: R, Bioconductor (limma), downloaded live from NCBI GEO
# ---------------------------------------------------------------

library(limma)

counts <- as.matrix(read.csv("data/counts_matrix.csv", row.names = 1))
group  <- factor(sub("_[0-9]+$", "", colnames(counts)), levels = c("NC", "T", "L"))
cat("Genes:", nrow(counts), " Samples:", ncol(counts), "\n")
cat("Groups:", paste(levels(group), table(group), sep = " x ", collapse = ", "), "\n\n")

# STEP 1 -- drop genes that are barely detected anywhere.
# A gene seen a handful of times carries noise, not signal, and testing it
# only costs statistical power once the p-values are corrected.
keep   <- rowSums(counts >= 10) >= 3
counts <- counts[keep, ]
cat("Genes kept after filtering:", nrow(counts), "\n")

# STEP 2 -- normalise for library size and put the data on a log scale.
# Samples are not sequenced to equal depth, so raw counts are not comparable.
cpm   <- t(t(counts) / colSums(counts)) * 1e6
logcpm <- log2(cpm + 1)

# STEP 3 -- do the samples group as the design says they should?
png("rnaseq_mds.png", width = 1500, height = 600, res = 150)
par(mfrow = c(1, 2))
plotMDS(logcpm, col = as.integer(group), pch = 19, cex = 1.4,
        main = "Samples cluster by treatment group")
legend("topright", legend = levels(group), col = 1:3, pch = 19, bty = "n")

# STEP 4 -- fit the model and compare treated against control.
design <- model.matrix(~ 0 + group)
colnames(design) <- levels(group)
fit  <- lmFit(logcpm, design)
cont <- makeContrasts(T_vs_NC = T - NC, L_vs_NC = L - NC, levels = design)
fit2 <- eBayes(contrasts.fit(fit, cont), trend = TRUE, robust = TRUE)

for (cname in colnames(cont)) {
  res <- topTable(fit2, coef = cname, number = Inf, sort.by = "P")
  up   <- sum(res$adj.P.Val < 0.05 & res$logFC >  1)
  down <- sum(res$adj.P.Val < 0.05 & res$logFC < -1)
  cat(sprintf("\n%s:  %d genes up, %d genes down  (adj.P < 0.05, |log2FC| > 1)\n",
              cname, up, down))
  cat("Top 10 by p-value:\n")
  print(round(head(res[, c("logFC", "AveExpr", "P.Value", "adj.P.Val")], 10), 4))
  write.csv(res, paste0("deg_", cname, ".csv"))
}

# STEP 5 -- volcano plot for the main comparison.
res <- topTable(fit2, coef = "T_vs_NC", number = Inf)
sig <- res$adj.P.Val < 0.05 & abs(res$logFC) > 1
plot(res$logFC, -log10(res$P.Value), pch = 20, cex = 0.5,
     col = ifelse(sig, "firebrick", "grey70"),
     xlab = "log2 fold change (treated / control)", ylab = "-log10 p",
     main = "Treated vs control")
abline(h = -log10(0.05), v = c(-1, 1), lty = 2, col = "grey40")
top <- head(res[sig, ], 12)
text(top$logFC, -log10(top$P.Value), rownames(top), cex = 0.55, pos = 3)
dev.off()
cat("\nSaved plots: rnaseq_mds.png\n")
