# Single-cell analysis reveals heterogeneous differentiation trajectories and predominant cartilage-like states in human urine-derived stem cells

This repository contains the analysis scripts associated with the manuscript.

The repository is organized into three main sections:

- `scRNA-Seq/` – single-cell RNA-seq analyses
- `bulkRNA-Seq/` – bulk RNA-seq analyses
- `qPCR/` – qPCR analyses

---

## Revision-focused repository structure

The current public version of the repository is centered on the **revision analysis workflow**.

### Main revision pipeline

The revised single-cell workflow is located in:

`scRNA-Seq/revision/`

Key files:

- `00_revision_config.R` – central configuration file for local input paths
- `00_revision_style_and_utils.R` – shared plotting and helper functions
- `01_uUSC_revision_pipeline.R` – preprocessing and clustering of undifferentiated USC
- `02_uUSC_annotation_and_developmental_potential.R` – marker-based annotation and CytoTRACE2 analysis
- `03_chondrogenic_USC_revision_pipeline.R` – preprocessing and clustering of chondrogenically differentiated USC
- `04_cartilage_reference_build_and_annotation.R` – healthy cartilage reference construction and annotation
- `05_integrate_uUSC_chUSC_and_map_to_reference.R` – integration of uUSC and chUSC and mapping to reference
- `06_chondrogenic_state_scores_and_artifact_checks.R` – lineage and chondrogenic state scoring
- `07_pseudotime_revision.R` – pseudotime analysis
- `08_revision_singlecell_figure_support.R` – helper code for revision figures
- `09_marker_pipeline.R` – marker-based cluster summaries along pseudotime
- `run_revision_pipeline.R` – master script to run the revision workflow

A revision bulk RNA-seq volcano plotting script is located in:

`bulkRNA-Seq/revision/10_bulkVolcanos.R`

---

## How to run the revision pipeline

### 1. Configure local paths

Before running the analysis, edit:

`scRNA-Seq/revision/00_revision_config.R`

This file is intended as a **template**.  
Machine-specific local file paths are **not included** in the public repository.

Users should add their own local paths to the required input files before running the scripts.

### 2. Run the scripts

The main revision workflow can be executed from:

`scRNA-Seq/revision/run_revision_pipeline.R`

This script runs the revision analysis in sequential order.

### 3. Output

Pipeline outputs are written to:

`scRNA-Seq/revision/revision_outputs/`

These generated result files are not required to be version-controlled.

---

## Notes on data availability

The repository contains the analysis code, but does not include all raw or intermediate input files required to run every script end-to-end.

Users may need to provide:

- undifferentiated USC input matrices and metadata
- chondrogenically differentiated USC input matrices and metadata
- healthy cartilage reference input files
- bulk RNA-seq differential expression result tables

These input locations should be defined locally in `00_revision_config.R`.

---

## Repository overview

### `scRNA-Seq/`
Contains the public revision single-cell workflow in `scRNA-Seq/revision/`.

### `bulkRNA-Seq/`
Contains bulk RNA-seq scripts, including the revision volcano plot script in `bulkRNA-Seq/revision/`.

### `qPCR/`
Contains qPCR analysis scripts associated with the manuscript.

---

## Package environment

The analyses were prepared in R and rely on a set of commonly used single-cell and transcriptomics packages, including Seurat, ggplot2, CytoTRACE2, Slingshot, DESeq2, and related dependencies.

Because package versions may differ between systems, users are encouraged to document their local session information before reproducing the workflow.

---

## Reproducibility note

For the public repository version, machine-specific local paths and private directory structures were removed from the scripts and replaced by a central configuration-based setup.

This restructuring was done to improve portability and reproducibility of the revision workflow.
