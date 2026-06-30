# Data availability and expected local inputs

The repository is code-only. To rerun the pipeline, download or prepare the following local inputs and point `scRNA-Seq/revision/00_revision_config.local.R` to them. The local override file is ignored by Git.

## Public sequencing inputs

| Input group | Source | Config key |
|---|---|---|
| uUSC count matrix | GEO GSE307232 | `input_paths$uusc_matrix` |
| uUSC gene annotation | GEO GSE307232 | `input_paths$uusc_genes` |
| uUSC cell metadata | GEO GSE307232 | `input_paths$uusc_metadata` |
| chUSC count matrix | GEO GSE307232 | `input_paths$chusc_matrix` |
| chUSC gene annotation | GEO GSE307232 | `input_paths$chusc_genes` |
| chUSC cell metadata | GEO GSE307232 | `input_paths$chusc_metadata` |
| Normal cartilage reference directory | GEO GSE220243 | `input_paths$cartilage_reference_dir` |
| Bulk differential-expression table, osteogenic comparison | GEO GSE306729 or local DESeq2 output | `input_paths$bulk_osteo_deg` |
| Bulk differential-expression table, chondrogenic comparison | GEO GSE306729 or local DESeq2 output | `input_paths$bulk_chondro_deg` |

## Local wet-lab inputs

The qPCR scripts require local QuantStudio export workbooks. These are not tracked in Git.

## Outputs

All generated outputs go to:

```text
scRNA-Seq/revision/revision_outputs/
```

This directory is ignored by Git because it contains regenerated plots, tables, and large R objects.
