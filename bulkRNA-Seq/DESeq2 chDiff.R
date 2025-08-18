library(DESeq2)
library(org.Hs.eg.db)
library(writexl)


filepath <- "raw_counts.csv"


raw_counts <- read.csv(filepath, sep = ";", header = TRUE, stringsAsFactors = FALSE, check.names = FALSE)


rownames(raw_counts) <- raw_counts[,1]


raw_counts <- raw_counts[,-1]


head(rownames(raw_counts))
head(colnames(raw_counts))

raw_counts_subset <- raw_counts[, c("WT_1", "WT_2", "WT_3",
                                    "CHONDR_WT_1", "CHONDR_WT_2", "CHONDR_WT_3")]


sample_conditions <- factor(c("WT", "WT", "WT", "CHONDR_WT", "CHONDR_WT", "CHONDR_WT"),
                            levels = c("WT", "CHONDR_WT"))
coldata <- data.frame(condition = sample_conditions)


dds <- DESeqDataSetFromMatrix(countData = raw_counts_subset,
                              colData = coldata,
                              design = ~ condition)


dds <- DESeq(dds)


res <- results(dds)

res_sig <- res[which(res$padj < 0.05), ]
res_filtered <- res[!is.na(res$padj), ]

res_filtered_df <- as.data.frame(res_filtered)
res_filtered_df$gene <- rownames(res_filtered_df)

gene_symbols <- mapIds(org.Hs.eg.db,
                       keys = res_filtered_df$gene,
                       column = "SYMBOL",
                       keytype = "ENSEMBL",
                       multiVals = "first")
res_filtered_df$gene_symbol <- gene_symbols

write_xlsx(list("DESeq2 Results" = res_filtered_df),
           path = "DESeq2_results_CHONDRvsWT.xlsx")
