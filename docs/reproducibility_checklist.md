# Reproducibility checklist

This checklist is intended for a reader who wants to rerun the public bioinformatics workflow from a fresh clone.

## What should be reproducible from this repository

- single-cell RNA-seq preprocessing and QC summaries for uUSC and chUSC;
- uUSC annotation and developmental-potential support tables;
- healthy-cartilage reference processing and annotation support tables;
- integrated uUSC/chUSC mapping to the cartilage reference;
- state-score, pseudotime, marker, CDH1/TOP2A, DEG, and atlas-mapping support outputs;
- bulk RNA-seq volcano support plots, if the local bulk DEG tables are supplied.

## What is not fully regenerated from code

The final manuscript figure PDF is an assembled publication artifact. It combines code-generated panels with wet-lab images, microscopy/IF panels, and external layout work. The code therefore reproduces the bioinformatics support panels and tables, not the final assembled figure PDF byte-for-byte.

## Clean-clone test

1. Clone the repository into a new directory.
2. Start R from the repository root.
3. Create `scRNA-Seq/revision/00_revision_config.local.R`.
4. Fill in `input_paths` for the local GEO files and cartilage-reference directory.
5. Run:

```r
source("scRNA-Seq/revision/run_revision_pipeline.R")
```

6. Check that outputs are created under:

```text
scRNA-Seq/revision/revision_outputs/
```

7. Compare the generated bioinformatics PDFs, CSVs, and workbook against the final manuscript panels and supplementary files.

For large-memory steps such as USC integration and integrated marker detection,
a fresh R session is recommended. On memory-constrained workstations, running
the full pipeline after a reboot or running later steps in a new R session can
avoid avoidable allocation failures without changing the analysis code.

## Expected limitations

- Package versions may affect clustering, UMAP geometry, and pseudotime ordering.
- Pseudotime is interpreted qualitatively in the manuscript.
- The study is single-donor and hypothesis-generating.
- Generated output folders and large intermediate R objects are intentionally ignored by Git.
