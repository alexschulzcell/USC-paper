library(Seurat)
library(Matrix)
library(stringr)
library(dplyr)


data_dir <- "Huang et al/GSE220243_RAW"

matrix_files <- list.files(data_dir, pattern = "matrix.mtx.gz$", full.names = TRUE)


get_sample_id <- function(path) {
  str_match(basename(path), "(GSM//d+_[^_]+)")[,2]
}


sample_groups <- list(
  Cart_Norm = c("GSM6797148_CartNorm1", "GSM6797149_CartNorm2", "GSM6797150_CartNorm3")
)


load_sample <- function(sample_id) {
  matrix_path   <- file.path(data_dir, paste0(sample_id, "_matrix.mtx.gz"))
  features_path <- file.path(data_dir, paste0(sample_id, "_features.tsv.gz"))
  barcodes_path <- file.path(data_dir, paste0(sample_id, "_barcodes.tsv.gz"))
  
  if (!all(file.exists(matrix_path, features_path, barcodes_path))) {
    warning(paste("Missing files for", sample_id))
    return(NULL)
  }
  

  mat <- ReadMtx(mtx = matrix_path, features = features_path, cells = barcodes_path)
  seu <- CreateSeuratObject(counts = mat, project = sample_id, min.cells = 3, min.features = 200)

  seu$sample <- sample_id
  seu$tissue <- ifelse(grepl("Men", sample_id), "Meniscus", "Cartilage")
  seu$condition <- ifelse(grepl("Norm", sample_id), "Normal", "OA")

  seu[["percent.mt"]] <- PercentageFeatureSet(seu, pattern = "^MT-")
  seu <- subset(seu, subset = percent.mt < 10)
  

  seu <- SCTransform(seu, vars.to.regress = "percent.mt", verbose = FALSE)
  return(seu)
}


selected_samples <- unlist(sample_groups)
seurat_list <- lapply(selected_samples, load_sample)
seurat_list <- Filter(Negate(is.null), seurat_list) 

reference_seurat <- merge(seurat_list[[1]], y = seurat_list[-1])


saveRDS(reference_seurat, file = "chondro_reference_seurat.rds")

