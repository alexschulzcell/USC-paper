USC paper single cell RNA-Seq, bulk RNA-Seq, qPCR analysis 

This repository contains all R scripts used for the analysis of RNA-Seq, bulk RNA-Seq, qPCR associated with the USC paper. 

The repository is organized into three main folders:
scRNA-Seq/ – single-cell RNA-seq analyses
bulkRNA-Seq/ – bulk RNA-seq analyses
qPCR/ – quantitative PCR analyses

scRNA-Seq
uUSC (undifferentiated USC)
Script							Description
uUSCs scRNA-Seq pipeline.R				Full scRNA-seq pipeline for undifferentiated USC cells.
uUSC Cellcycle analysis.R				Cell cycle scoring for undifferentiated USC cells.
uUSC Marker Genes.R					Identification of marker genes in uUSC cells.

chUSC (chondrogenically induced USC)
Script							Description
chRefCode.R						Code for chondrogenic reference dataset processing.
chRef QC.R						Quality control of the chondrogenic reference dataset.
chRef SCT.R						SCTransform normalization of the chondrogenic reference dataset.
chUSC + uUSC merge.R					Merge chUSC and uUSC single-cell datasets.
chUSCuUSC SCT + chRefMapping.R				SCTransform normalization and mapping of chUSC/uUSC to chondrogenic reference.
chUSCuUSC mapped to chRef GOsBP + Cluster.R		GO-BP from merged uUSC and chUSC dataset mapped to chondrogenic reference.
chUSC + uUSC Corr with Chondros + Pseudotime.R		Correlation analysis between merged chUSC and uUSC with chondrocytes; pseudotime trajectory analysis.
chUSC GO figures.R					Generate gene ontology figures of chondrocyte-related terms for chUSC cells.

QC
Script							Description
scQC.R							General single-cell quality control analysis.
BulkUp Score.R						Generate and map a score to show concordance with bulk RNA dataset.

bulkRNA-Seq
Script							Description
3D PCA.R						3D principal component analysis of bulk RNA-seq samples.
DESeq2 chDiff.R						Differential expression analysis of chondrogenic USC vs control using DESeq2.
DESeq2 oDiff.R						Differential expression analysis of osteogenic USC vs control using DESeq2.
diffVolcano.R						Generate volcano plots for differential expression results.

qPCR
Script							Description
qPCR (USC differentation).R				qPCR analysis of USC differentiation experiments.
qPCR (FBSvsHS).R					qPCR analysis comparing FBS vs HS culture conditions.



Suggested Running Order:

scRNA-Seq
1. uUSC characterisation and stemness analysis:
	uUSCs scRNA-Seq pipeline.R → uUSC Cellcycle analysis.R → uUSC Marker Genes.R
2. Cartilage reference preparation:
	chRefCode.R → chRef QC.R → chRef SCT.R
3. Merge uUSC and chUSC and map to chondrocyte reference:
	chUSC + uUSC merge.R → chUSCuUSC SCT + chRefMapping.R
4. Correlation to chondrocytes and chondrogenic differentiation in pseudotime:
	chUSCuUSC mapped to chRef GOsBP + Cluster.R → chUSC + uUSC Corr with Chondros + Pseudotime.R → chUSC GO figures.R

bulkRNA-Seq
1. 3D PCA.R
2. DESeq2 chDiff.R / DESeq2 oDiff.R
3. diffVolcano.R

qPCR
1. qPCR (USC differentation).R
2. qPCR (FBSvsHS).R

Notes:

Scripts often depend on outputs from previous steps; please follow the running order for reproducibility.
Scripts require R and Bioconductor packages such as Seurat, DESeq2, and tidyverse etc.