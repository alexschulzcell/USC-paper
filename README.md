# "Single-cell dissection of urine-derived stem cell hierarchies reveals robust chondrogenesis and clinical scalability" 

This repository contains all R scripts used for the analysis of RNA-Seq, bulk RNA-Seq, qPCR associated with the manuscript.

---

## Repository organization

The repository is organized into three main folders:

- `scRNA-Seq/` – single-cell RNA-seq analyses  
- `bulkRNA-Seq/` – bulk RNA-seq analyses  
- `qPCR/` – quantitative PCR analyses

---

## scRNA-Seq

### **uUSC (undifferentiated USC)**

| Script | Description |
|---|---|
| `uUSCs scRNA-Seq pipeline.R` | Full scRNA-seq pipeline for undifferentiated USC cells. |
| `uUSC Cellcycle analysis.R` | Cell cycle scoring for undifferentiated USC cells. |
| `uUSC Marker Genes.R` | Identification of marker genes in uUSC cells. |

---

### **chUSC (chondrogenically induced USC)**

| Script | Description |
|---|---|
| `chRefCode.R` | Code for chondrogenic reference dataset processing. |
| `chRef QC.R` | Quality control of the chondrogenic reference dataset. |
| `chRef SCT.R` | SCTransform normalization of the chondrogenic reference dataset. |
| `chUSC + uUSC merge.R` | Merge chUSC and uUSC single-cell datasets. |
| `chUSCuUSC SCT + chRefMapping.R` | SCTransform normalization and mapping of chUSC/uUSC to chondrogenic reference. |
| `chUSCuUSC mapped to chRef GOsBP + Cluster.R` | GO-BP from merged uUSC and chUSC dataset mapped to chondrogenic reference. |
| `chUSC + uUSC Corr with Chondros + Pseudotime.R` | Correlation analysis between merged chUSC and uUSC with chondrocytes; pseudotime trajectory analysis. |
| `chUSC GO figures.R` | Generate gene ontology figures of chondrocyte-related terms for chUSC cells. |

---

### **QC**

| Script | Description |
|---|---|
| `scQC.R` | General single-cell quality control analysis. |
| `BulkUp Score.R` | Generate and map a score to show concordance with bulk RNA dataset. |

---

## bulkRNA-Seq

| Script | Description |
|---|---|
| `3D PCA.R` | 3D principal component analysis of bulk RNA-seq samples. |
| `DESeq2 chDiff.R` | Differential expression analysis of chondrogenic USC vs control using DESeq2. |
| `DESeq2 oDiff.R` | Differential expression analysis of osteogenic USC vs control using DESeq2. |
| `diffVolcano.R` | Generate volcano plots for differential expression results. |

---

## qPCR

| Script | Description |
|---|---|
| `qPCR (USC differentation).R` | qPCR analysis of USC differentiation experiments. |
| `qPCR (FBSvsHS).R` | qPCR analysis comparing FBS vs HS culture conditions. |

---

## Suggested Running Order

### scRNA-Seq

1. **uUSC characterisation and stemness analysis:**  
   `uUSCs scRNA-Seq pipeline.R` → `uUSC Cellcycle analysis.R` → `uUSC Marker Genes.R`

2. **Cartilage reference preparation:**  
   `chRefCode.R` → `chRef QC.R` → `chRef SCT.R`

3. **Merge uUSC and chUSC and map to chondrocyte reference:**  
   `chUSC + uUSC merge.R` → `chUSCuUSC SCT + chRefMapping.R`

4. **Correlation to chondrocytes and chondrogenic differentiation in pseudotime:**  
   `chUSCuUSC mapped to chRef GOsBP + Cluster.R` → `chUSC + uUSC Corr with Chondros + Pseudotime.R` → `chUSC GO figures.R`

### bulkRNA-Seq

1. `3D PCA.R`  
2. `DESeq2 chDiff.R` / `DESeq2 oDiff.R`  
3. `diffVolcano.R`

### qPCR

1. `qPCR (USC differentation).R`  
2. `qPCR (FBSvsHS).R`

---

## Repository tree 

- **scRNA-Seq/**
  - **QC/**
    - [`scQC.R`](scRNA-Seq/QC/scQC.R)
    - [`BulkUp Score.R`](scRNA-Seq/QC/BulkUp%20Score.R)
  - **uUSC/** (undifferentiated USC)
    - [`uUSCs scRNA-Seq pipeline.R`](scRNA-Seq/uUSC/uUSCs%20scRNA-Seq%20pipeline.R)
    - [`uUSC Cellcycle analysis.R`](scRNA-Seq/uUSC/uUSC%20Cellcycle%20analysis.R)
    - [`uUSC Marker Genes.R`](scRNA-Seq/uUSC/uUSC%20Marker%20Genes.R)
  - **chUSC/** (chondrogenically induced USC)
    - [`chRefCode.R`](scRNA-Seq/chUSC/chRefCode.R)
    - [`chRef QC.R`](scRNA-Seq/chUSC/chRef%20QC.R)
    - [`chRef SCT.R`](scRNA-Seq/chUSC/chRef%20SCT.R)
    - [`chUSC + uUSC merge.R`](scRNA-Seq/chUSC/chUSC%20+%20uUSC%20merge.R)
    - [`chUSCuUSC SCT + chRefMapping.R`](scRNA-Seq/chUSC/chUSCuUSC%20SCT%20+%20chRefMapping.R)
    - [`chUSCuUSC mapped to chRef GOsBP + Cluster.R`](scRNA-Seq/chUSC/chUSCuUSC%20mapped%20to%20chRef%20GOsBP%20+%20Cluster.R)
    - [`chUSC + uUSC Corr with Chondros + Pseudotime.R`](scRNA-Seq/chUSC/chUSC%20+%20uUSC%20Corr%20with%20Chondros%20+%20Pseudotime.R)
    - [`chUSC GO figures.R`](scRNA-Seq/chUSC/chUSC%20GO%20figures.R)

- **bulkRNA-Seq/**
  - [`3D PCA.R`](bulkRNA-Seq/3D%20PCA.R)
  - [`DESeq2 chDiff.R`](bulkRNA-Seq/DESeq2%20chDiff.R)
  - [`DESeq2 oDiff.R`](bulkRNA-Seq/DESeq2%20oDiff.R)
  - [`diffVolcano.R`](bulkRNA-Seq/diffVolcano.R)

- **qPCR/**
  - [`qPCR (USC differentation).R`](qPCR/qPCR%20(USC%20differentation).R)
  - [`qPCR (FBSvsHS).R`](qPCR/qPCR%20(FBSvsHS).R)


## Required packages (R 4.5.1)

| Package / Tool          |                            Version |
| ----------------------- | ---------------------------------: |
| Seurat                  |                              5.3.0 |
| ggplot2                 |                              3.5.2 |
| ggrepel                 |                              0.9.6 |
| viridis                 |                              0.6.5 |
| RColorBrewer            |                              1.1.3 |
| AUCell                  |                             1.30.1 |
| CytoTRACE2              |                              1.1.0 |
| VIPER                   |                             1.42.0 |
| DoRothEA (A/B regulons) |                             1.20.0 |
| Slingshot               |                             2.16.0 |
| clusterProfiler         |                             4.16.0 |
| DESeq2                  |                             1.48.1 |
| org.Hs.eg.db            |                             3.21.0 |
| plotly                  | 							4.11.0 |
| htmlwidgets             | 							 1.6.4 |
