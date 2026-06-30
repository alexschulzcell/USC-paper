# A single-donor proof-of-concept single-cell analysis maps heterogeneous differentiation trajectories toward cartilage-like states in human urine-derived stem cells

This repository contains the analysis code accompanying the final Revision 2 manuscript:

> Schulz A, Brockmann EM, Zentgraf M, Baur AS, Uebe S, Ekici AB, Dedden M, Zundler S, Thiel CT.
> *A single-donor proof-of-concept single-cell analysis maps heterogeneous differentiation trajectories toward cartilage-like states in human urine-derived stem cells.*

Repository URL: <https://github.com/alexschulzcell/USC-paper>

## Scope and interpretation

This is a **single-donor, proof-of-concept** study (**n = 1 donor**). The analyses are **hypothesis-generating**. They describe transcriptional states, candidate differentiation trajectories, and cartilage-reference similarity in this donor. They are not powered for donor-independent, population-level, or translational conclusions.

The final manuscript interpretation is deliberately conservative:

- USC differentiation is heterogeneous.
- A candidate transient, aggregation-associated state is associated with **CDH1** expression.
- Pseudotime is interpreted qualitatively because fine-grained ordering is not fully robust.
- Only a minority of cells show confident transcriptional similarity to mature/articular cartilage reference states.

## Data availability

| Dataset | Accession |
|---|---|
| Single-cell RNA-seq, uUSC and chUSC | GEO [GSE307232](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307232) |
| Bulk RNA-seq | GEO [GSE306729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306729) |
| Healthy cartilage reference, Huang et al. | GEO [GSE220243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220243) |

Preprint DOI: [10.1101/2025.09.26.678723](https://doi.org/10.1101/2025.09.26.678723)

The repository contains **code only**. Raw sequencing data, intermediate R objects, generated figures, and generated supplementary workbooks are not version-controlled.

## Repository layout

```text
.
|-- README.md
|-- LICENSE
|-- CITATION.cff
|-- package_versions_revision.csv
|-- sessionInfo_revision.txt
|-- scRNA-Seq/
|   `-- revision/                  # main final R2 single-cell workflow
|-- bulkRNA-Seq/
|   `-- revision/10_bulkVolcanos.R # final bulk volcano support
|-- qPCR/                          # qPCR support scripts
|-- docs/                          # manuscript-to-code and provenance notes
`-- archive/
    `-- legacy_R1/                 # older scripts kept for transparency only
```

## Main final R2 workflow

The public single-cell workflow is in `scRNA-Seq/revision/`.

| Step | Script | Purpose |
|---:|---|---|
| 00 | `00_revision_config.R` | Central public input-path defaults; local paths are supplied via the ignored `00_revision_config.local.R` override. |
| 00 | `00_revision_style_and_utils.R` | Shared plotting theme and helper functions. |
| 01 | `01_uUSC_revision_pipeline.R` | uUSC import, QC, normalization, clustering, markers. |
| 02 | `02_uUSC_annotation_and_developmental_potential.R` | uUSC programme scores, cell-cycle context, CytoTRACE2 projection, enrichment support. |
| 03 | `03_chondrogenic_USC_revision_pipeline.R` | chUSC import, QC, normalization, clustering, markers. |
| 04 | `04_cartilage_reference_build_and_annotation.R` | Healthy cartilage reference atlas build and marker-panel annotation. |
| 05 | `05_integrate_uUSC_chUSC_and_map_to_reference.R` | uUSC/chUSC integration and cartilage-reference label transfer. |
| 06 | `06_chondrogenic_state_scores_and_artifact_checks.R` | Chondrogenic, fibrocartilage, hypertrophic, contractile, and mesenchymal state scores. |
| 07 | `07_pseudotime_revision.R` | Initial Slingshot pseudotime analysis. |
| 08 | `08_revision_singlecell_figure_support.R` | Shared figure-support functions for single-cell panels. |
| 09 | `09_marker_pipeline.R` | Integrated cluster markers linked to coarse pseudotime bins. |
| 10 | `10_pseudotime_epithelial_subset.R` | Pseudotime after excluding off-trajectory clusters on the existing embedding. |
| 11 | `11_pseudotime_epithelial_reintegrated.R` | Strict re-integration, re-clustering, re-embedding, and pseudotime of the epithelial-derived subset. |
| 12 | `12_cdh1_dynamics.R` | CDH1 and TOP2A dynamics across qualitative pseudotime. |
| 13 | `13_deg_supplementary_table.R` | Final cluster annotation and complete DEG supplementary workbook support. |
| 14 | `14_atlas_mapping_probabilistic.R` | Probabilistic cartilage-atlas mapping summaries and confidence-threshold plots. |

Run all final single-cell steps from the repository root:

```r
source("scRNA-Seq/revision/run_revision_pipeline.R")
```

or:

```bash
Rscript scRNA-Seq/revision/run_revision_pipeline.R
```

Important: run from the **repository root**. The scripts intentionally use root-relative paths.

## Inputs

Before running the workflow, create a local override file:

```text
scRNA-Seq/revision/00_revision_config.local.R
```

This file is ignored by Git. Use it to fill in the `input_paths` list with local paths to:

- uUSC matrix, gene annotation, and cell metadata files from GSE307232.
- chUSC matrix, gene annotation, and cell metadata files from GSE307232.
- the normal-cartilage reference directory from GSE220243.
- bulk differential-expression result tables used for the final volcano support.

Minimal template:

```r
input_paths$uusc_matrix <- "path/to/GSM9219594_uDGE_count_matrix.mtx.gz"
input_paths$uusc_genes <- "path/to/GSM9219594_uDGE_all_genes.csv.gz"
input_paths$uusc_metadata <- "path/to/GSM9219594_uDGE_cell_metadata.csv.gz"

input_paths$chusc_matrix <- "path/to/GSM9219595_chDGE_count_matrix.mtx.gz"
input_paths$chusc_genes <- "path/to/GSM9219595_chDGE_all_genes.csv.gz"
input_paths$chusc_metadata <- "path/to/GSM9219595_chDGE_cell_metadata.csv.gz"

input_paths$cartilage_reference_dir <- "path/to/GSE220243_reference_directory"

# Optional, only needed for the bulk volcano support script:
input_paths$bulk_osteo_deg <- "path/to/bulk_osteogenic_DESeq2_results.xlsx"
input_paths$bulk_chondro_deg <- "path/to/bulk_chondrogenic_DESeq2_results.xlsx"
```

Generated outputs are written under:

```text
scRNA-Seq/revision/revision_outputs/
```

This folder is ignored by Git.

## Bulk RNA-seq and qPCR support

The final bulk volcano support script is:

```text
bulkRNA-Seq/revision/10_bulkVolcanos.R
```

The qPCR support scripts are:

```text
qPCR/USC_differentiation_qPCR.R
qPCR/FBS_vs_HS_qPCR.R
```

These scripts require local count or QuantStudio export files and are documented separately in `bulkRNA-Seq/README.md` and `qPCR/README.md`.

## Documentation for readers

For a quick map from manuscript claims to code, start here:

- `docs/manuscript_to_code_map.md`
- `docs/final_panel_outputs.md`
- `docs/figure_provenance.md`
- `docs/data_availability.md`
- `docs/cluster_classification_epithelial.md`
- `docs/reproducibility_checklist.md`

## Archive

Older Revision 1 scripts are kept under:

```text
archive/legacy_R1/
```

They are retained for transparency only. They are not the canonical code path for the final Revision 2 manuscript.

## Software environment

Package versions used for the public revision workflow are listed in:

- `package_versions_revision.csv`
- `sessionInfo_revision.txt`

Because single-cell workflows can be sensitive to package versions, users should record their own `sessionInfo()` when rerunning the pipeline.

## License

Code in this repository is released under the MIT License. See `LICENSE`.
