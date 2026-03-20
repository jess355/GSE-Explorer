# Test script for Excel export functionality
library(GEOquery)
library(limma)
library(Biobase)
library(openxlsx)

cat("Starting Excel export test...\n\n")

# Test if openxlsx is available
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("openxlsx package is not installed. Please install it first.")
}
cat("✓ openxlsx package loaded\n")

# Fetch test dataset
cat("\nFetching test dataset GSE19188...\n")
gse_obj <- getGEO("GSE19188", GSEMatrix = TRUE, getGPL = FALSE)
if (is.list(gse_obj)) {
  gse <- gse_obj[[1]]
} else {
  gse <- gse_obj
}
cat("✓ Dataset fetched successfully\n")

# Get expression data
expr_data <- exprs(gse)
cat("✓ Expression data extracted:", nrow(expr_data), "genes,", ncol(expr_data), "samples\n")

# Get phenotype data and create groups
pheno_data <- pData(gse)
group <- factor(pheno_data$characteristics_ch1)
cat("✓ Groups created:", nlevels(group), "levels\n")

# Run Limma analysis
cat("\nRunning Limma analysis...\n")
design <- model.matrix(~0 + group)
colnames(design) <- make.names(levels(group))

fit <- lmFit(expr_data, design)

contrast_levels <- make.names(head(levels(group), 2))
contrast_formula <- makeContrasts(
  contrasts = paste(contrast_levels[1], contrast_levels[2], sep = "-"), 
  levels = design
)

fit2 <- contrasts.fit(fit, contrast_formula)
fit2 <- eBayes(fit2)

limma_results <- topTable(fit2, number = Inf, adjust.method = "BH")
cat("✓ Limma analysis complete:", nrow(limma_results), "genes analyzed\n")

# Display summary
n_sig_p <- sum(limma_results$P.Value < 0.05, na.rm = TRUE)
n_sig_fdr <- sum(limma_results$adj.P.Val < 0.1, na.rm = TRUE)
cat("  -", n_sig_p, "genes with p < 0.05\n")
cat("  -", n_sig_fdr, "genes with FDR < 0.1\n")

# Test Excel export
cat("\nTesting Excel export...\n")
output_file <- "test_limma_export.xlsx"

wb <- createWorkbook()
addWorksheet(wb, "LIMMA Results")

# Prepare data with row names as a column
results_df <- limma_results
results_df <- cbind(Gene = rownames(results_df), results_df)
rownames(results_df) <- NULL

writeData(wb, "LIMMA Results", results_df)

# Format header
headerStyle <- createStyle(
  fontSize = 12,
  fontColour = "white",
  halign = "center",
  fgFill = "#4F81BD",
  border = "TopBottom",
  borderColour = "#4F81BD",
  textDecoration = "bold"
)
addStyle(wb, "LIMMA Results", headerStyle, rows = 1, cols = 1:ncol(results_df), gridExpand = TRUE)

# Auto-size columns
setColWidths(wb, "LIMMA Results", cols = 1:ncol(results_df), widths = "auto")

# Add filter
addFilter(wb, "LIMMA Results", row = 1, cols = 1:ncol(results_df))

# Save workbook
saveWorkbook(wb, output_file, overwrite = TRUE)

cat("✓ Excel file created:", output_file, "\n")

# Verify file exists and check size
if (file.exists(output_file)) {
  file_info <- file.info(output_file)
  cat("✓ File verified - Size:", round(file_info$size / 1024, 2), "KB\n")
  
  # Read back and verify
  wb_check <- loadWorkbook(output_file)
  data_check <- read.xlsx(output_file, sheet = "LIMMA Results")
  cat("✓ File readable - Contains", nrow(data_check), "rows and", ncol(data_check), "columns\n")
  
  cat("\nFirst 5 rows of exported data:\n")
  print(head(data_check, 5))
  
  cat("\n✓✓✓ Excel export test PASSED! ✓✓✓\n")
  cat("Test file created:", normalizePath(output_file), "\n")
} else {
  cat("✗ ERROR: File was not created\n")
}
