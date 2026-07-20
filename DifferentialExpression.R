# ==========================================
# 1. Setup & Installation
# ==========================================
# Use BiocManager for Bioconductor packages (install.packages("DESeq2") will fail)
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("DESeq2", quietly = TRUE)) BiocManager::install("DESeq2")

# Only load libraries that are actually used in this script
library(DESeq2)

# ==========================================
# 2. Data Import & Cleaning
# ==========================================
# Read count matrix and metadata
countMatrix <- read.table("multi_brain", header = TRUE, row.names = 1, sep = "\t")
metadata <- read.delim("meta_data", header = TRUE, row.names = 1)

# Remove non-count columns (e.g., annotation columns from featureCounts)
columns_to_remove <- c("Chr", "Start", "End", "Strand", "Length")
countMatrix <- countMatrix[, !(names(countMatrix) %in% columns_to_remove)]

# ==========================================
# 3. Sanity Checks & Matching
# ==========================================
# Check if all samples in countMatrix have metadata
if (!all(rownames(metadata) %in% colnames(countMatrix))) {
  stop("Sample names in metadata do not match countMatrix column names!")
}

# CRITICAL: Ensure the columns of the countMatrix match the row order of the metadata exactly
countMatrix <- countMatrix[, rownames(metadata)]

# ==========================================
# 4. DESeq2 Setup & Normalization
# ==========================================
# Ensure the condition column is a factor and set the reference level (Control)
# Setting "sham" as the reference means results will show: 2week vs sham
metadata$condition <- as.factor(metadata$condition)
metadata$condition <- relevel(metadata$condition, ref = "sham")

# Create DESeqDataSet
dds <- DESeqDataSetFromMatrix(countData = countMatrix, colData = metadata, design = ~ condition)

# Estimate size factors and extract normalized counts
dds <- estimateSizeFactors(dds)
normalized_counts <- counts(dds, normalized = TRUE)

# Write normalized counts to file
write.table(normalized_counts, file = "normalized_counts.txt", sep = "\t", quote = FALSE, col.names = NA)

# ==========================================
# 5. Differential Expression Analysis
# ==========================================
# Run DESeq2 pipeline
dds <- DESeq(dds)

# Extract results (contrast is technically redundant here since we set 'sham' as reference, 
# but it is good practice to be explicit)
result <- results(dds, contrast = c("condition", "2week", "sham"))

# Optional but recommended: Apply Log2 Fold Change shrinkage for better visualization/ranking
# Requires installing the "ashr" package: BiocManager::install("ashr")
# result <- lfcShrink(dds, contrast = c("condition", "2week", "sham"), res = result, type = "ashr")

# Convert to data frame, remove NAs, and export
res_df <- as.data.frame(result)
res_df <- na.omit(res_df)

write.csv(res_df, file = "2week_vs_sham.csv", row.names = TRUE)