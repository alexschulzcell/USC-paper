library(writexl)
library(org.Hs.eg.db)
library(DESeq2)

# File path to the CSV
file_path <- filepath <- "raw_counts.csv"

# Read CSV correctly (semicolon-separated, avoid auto-renaming columns)
raw_counts <- read.csv(file_path, sep = ";", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)

# Set rownames to Ensembl IDs (first column)
rownames(raw_counts) <- raw_counts[,1]

# Remove the ID column
raw_counts <- raw_counts[,-1]

# Quick check
head(rownames(raw_counts))
head(colnames(raw_counts))

# Subset columns for your comparison: WT vs OSTEO
raw_counts_subset <- raw_counts[, c("WT_1", "WT_2", "WT_3", 
                                    "OsteoLAMA5_WT_1", "OsteoLAMA5_WT_2", "OsteoLAMA5_WT_3")]

# Define sample conditions
sample_conditions <- factor(c("WT", "WT", "WT", "OSTEO", "OSTEO", "OSTEO"), 
                            levels = c("WT", "OSTEO"))
coldata <- data.frame(condition = sample_conditions)

# Create DESeq2 dataset
dds <- DESeqDataSetFromMatrix(countData = raw_counts_subset, 
                              colData = coldata, 
                              design = ~ condition)

# Run DESeq2
dds <- DESeq(dds)

# Extract results
res <- results(dds)

# Filter significant results
res_sig <- res[which(res$padj < 0.05), ]
res_filtered <- res[!is.na(res$padj), ]

# Convert to data frame and add gene names
res_filtered_df <- as.data.frame(res_filtered)
res_filtered_df$gene <- rownames(res_filtered_df)

# Map Ensembl IDs to gene symbols
gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = res_filtered_df$gene,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")
res_filtered_df$gene_symbol <- gene_symbols

# Save results to Excel
write_xlsx(list("DESeq2 Results" = res_filtered_df), 
           path = "DESeq2_results_Osteo_vs_WT.xlsx")
