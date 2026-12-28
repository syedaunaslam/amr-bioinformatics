# Build a gene x sample expression matrix from the GEO workbook.
# Each of the nine sheets is one sample: NC = untreated control,
# T and L = two sub-lethal endolysin exposure conditions, 3 replicates each.
library(readxl)

path   <- "data/GSE327881_LNT113_Normalized_counts.xlsx"
sheets <- excel_sheets(path)
cat("Samples found:", paste(sheets, collapse=", "), "\n")

mat <- NULL
for (s in sheets) {
  d <- read_excel(path, sheet = s)
  v <- d[["Expression value"]]
  names(v) <- d[["Name"]]
  if (is.null(mat)) mat <- data.frame(row.names = d[["Name"]])
  mat[[s]] <- v[rownames(mat)]
}
mat <- as.matrix(mat)
cat("Matrix:", nrow(mat), "genes x", ncol(mat), "samples\n")
write.csv(mat, "data/counts_matrix.csv")
cat("Saved data/counts_matrix.csv\n")
