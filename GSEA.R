# ==========================================
# 1. Setup & Libraries
# ==========================================
library(clusterProfiler)
library(enrichplot)
library(ggplot2)
library(dplyr)
library(org.Dr.eg.db)

# ==========================================
# 2. Data Loading & ID Mapping
# ==========================================
# Load DEG results
gliomas_deg <- read.csv('hcfab_vs_control_new.csv')

# Standardize column name for gene symbols
colnames(gliomas_deg)[colnames(gliomas_deg) == "Gene_names"] <- "SYMBOL"

# Map SYMBOL to ENTREZID (Zebrafish database)
ids <- bitr(gliomas_deg$SYMBOL, fromType = "SYMBOL", toType = "ENTREZID", OrgDb = org.Dr.eg.db)

# Join the mapped IDs back to the original dataframe
result_df <- ids %>% left_join(gliomas_deg, by = "SYMBOL")
result_df <- na.omit(result_df)

# ==========================================
# 3. Calculate Ranking Metric
# ==========================================
# CRITICAL FIX: The correct formula for GSEA ranking is sign(log2FC) * -log10(pvalue).
# Your original code used subtraction (-) instead of multiplication (*), 
# and natural log instead of log10, which breaks the GSEA ranking.
result_df$rank <- sign(result_df$log2FoldChange) * -log10(result_df$pvalue)

# Create and sort the ranked gene list using ENTREZID (required for gseGO and gseKEGG)
gene_list <- result_df$rank
names(gene_list) <- result_df$ENTREZID
gene_list <- sort(gene_list, decreasing = TRUE)

# ==========================================
# 4. Gene Ontology (GO) GSEA
# ==========================================
# Note: 'nPerm' is deprecated in newer versions of clusterProfiler. It is removed.
gse_go <- gseGO(geneList      = gene_list, 
                ont           = "ALL", 
                keyType       = "ENTREZID", # Changed to ENTREZID for reliability
                minGSSize     = 3, 
                maxGSSize     = 800, 
                pvalueCutoff  = 0.05, 
                pAdjustMethod = "none",    # Consider "BH" for multiple testing correction
                verbose       = TRUE, 
                OrgDb         = org.Dr.eg.db)

# Save GO results
gsea_go_df <- as.data.frame(gse_go)
write.csv(gsea_go_df, 'hcfab_vs_control_go.csv', row.names = TRUE)

# ==========================================
# 5. KEGG Pathway GSEA
# ==========================================
# Reusing the same sorted 'gene_list' since KEGG also uses ENTREZID
kegg_organism <- "dre" # Danio rerio

gse_kegg <- gseKEGG(geneList       = gene_list,
                    organism       = kegg_organism,
                    minGSSize      = 3,
                    maxGSSize      = 800,
                    pvalueCutoff   = 0.05,
                    pAdjustMethod  = "none",
                    keyType        = "ncbi-geneid")

# Save KEGG results
gsea_kegg_df <- as.data.frame(gse_kegg)
write.csv(gsea_kegg_df, "hcfab_vs_control_kegg.csv", row.names = TRUE)