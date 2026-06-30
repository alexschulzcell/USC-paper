# Single-cell analysis reveals heterogeneous differentiation trajectories and predominant cartilage-like states in human urine-derived stem cells

This repository contains the analysis scripts associated with the manuscript above.

> **Scope and interpretation.** This is a **single-donor, proof-of-concept** study (n = 1 donor).
> The analyses are **hypothesis-generating** and are intended to describe and explore the
> transcriptional states and candidate differentiation trajectories of urine-derived stem
> cells (USC) in this donor. They are **not** powered for population-level or statistically
> generalizable conclusions. Please interpret all results accordingly.

---

## Data availability

| Dataset | Accession |
|---|---|
| Single-cell RNA-seq (uUSC / chUSC) | **GEO [GSE307232](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307232)** |
| Bulk RNA-seq | **GEO [GSE306729](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE306729)** |
| Healthy cartilage reference (Huang et al.) | **GEO [GSE220243](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE220243)** |

Preprint: **bioRxiv [10.1101/2025.09.26.678723](https://doi.org/10.1101/2025.09.26.678723)**

The repository contains the **analysis code only**. Raw and intermediate input files
(count matrices, metadata, reference data, DE tables) are **not** version-controlled here;
they are obtained from the GEO accessions above and referenced via local paths in the
configuration file (see *How to run*).

---

## Repository structure

```
.
├── README.md
├── LICENSE                          # MIT
├── package_versions_revision.csv    # package versions used for the revision analyses
├── sessionInfo_revision.txt         # R sessionInfo() for the revision analyses
├── scRNA-Seq/
│   ├── QC/                          # single-cell QC scripts
│   ├── uUSC/                        # undifferentiated USC (legacy R1 scripts)
│   ├── chUSC/                       # chondrogenic USC + cartilage reference (legacy R1 scripts)
│   └── revision/                    # >>> main public revision pipeline (R2) <<<
├── bulkRNA-Seq/
│   ├── *.R                          # legacy bulk DESeq2 / volcano scripts
│   └── revision/10_bulkVolcanos.R   # revision bulk volcano plot
└── qPCR/                            # qPCR analysis scripts
```

The current public version of the repository is centered on the **revision analysis
workflow** in `scRNA-Seq/revision/`. The legacy directories (`scRNA-Seq/uUSC/`,
`scRNA-Seq/chUSC/`, top-level `bulkRNA-Seq/*.R`) are kept for transparency and document
the original (Revision 1) analyses.

### Main revision pipeline (`scRNA-Seq/revision/`)

| Script | Purpose |
|---|---|
| `00_revision_config.R` | Central configuration — **the only file you edit** to set local input paths |
| `00_revision_style_and_utils.R` | Shared plotting and helper functions |
| `01_uUSC_revision_pipeline.R` | Preprocessing and clustering of undifferentiated USC |
| `02_uUSC_annotation_and_developmental_potential.R` | Marker-based annotation and CytoTRACE2 analysis |
| `03_chondrogenic_USC_revision_pipeline.R` | Preprocessing and clustering of chondrogenic USC |
| `04_cartilage_reference_build_and_annotation.R` | Healthy cartilage reference construction and annotation |
| `05_integrate_uUSC_chUSC_and_map_to_reference.R` | Integration of uUSC + chUSC and mapping to reference |
| `06_chondrogenic_state_scores_and_artifact_checks.R` | Lineage and chondrogenic state scoring + artifact checks |
| `07_pseudotime_revision.R` | Pseudotime analysis |
| `08_revision_singlecell_figure_support.R` | Helper code for revision figures |
| `09_marker_pipeline.R` | Marker-based cluster summaries along pseudotime |
| `run_revision_pipeline.R` | Master script that sources the steps in order |

The revision bulk RNA-seq volcano script is `bulkRNA-Seq/revision/10_bulkVolcanos.R`.

---

## How to run the revision pipeline

### 1. Obtain the input data
Download the relevant files from the GEO accessions listed under *Data availability*.

### 2. Configure local paths
Edit **only** `scRNA-Seq/revision/00_revision_config.R`. It defines an `input_paths`
list whose entries default to `NA`; fill in the paths to your local copies of the input
files. Machine-specific paths are intentionally **not** stored in this repository.

### 3. Run
Run the workflow from `scRNA-Seq/revision/run_revision_pipeline.R`, which sources the
numbered steps in sequence. Set the working directory to the repository root (or to
`scRNA-Seq/revision/`; the config attempts to recover the project root automatically).

### 4. Output
Outputs are written to `scRNA-Seq/revision/revision_outputs/` (git-ignored, regenerated
locally).

---

## Software environment

The analyses were performed in R using Seurat, ggplot2, CytoTRACE2, Slingshot, DESeq2 and
related dependencies. Exact versions are documented in:

- `package_versions_revision.csv` — package versions
- `sessionInfo_revision.txt` — full `sessionInfo()` output

Because package versions may differ between systems, please record your own session
information before reproducing the workflow.

---

## Reproducibility note

For the public repository, machine-specific local paths and private directory structures
were removed from the scripts and replaced by a central, configuration-based setup
(`00_revision_config.R`). No results were altered in this process — only input/output
path handling was refactored for portability.

---

## License

Code in this repository is released under the **MIT License** (see [`LICENSE`](LICENSE)).

## Citation

If you use this code, please cite the manuscript / preprint:

> Schulz A, Brockmann E, Zentgraf M, Baur AS, Uebe S, Ekici AB, Dedden M, Zundler S, Thiel CT.
> *Single-cell dissection of cell hierarchies in urine-derived stem cells – application to
> chondrogenesis and general scalability.* bioRxiv (2025).
> doi: [10.1101/2025.09.26.678723](https://doi.org/10.1101/2025.09.26.678723)

## Contact

Questions about the code: please open a GitHub issue, or contact the corresponding author
**Alexander Schulz** — <alexander.schulz@uk-erlangen.de>.
