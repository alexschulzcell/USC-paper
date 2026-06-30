# qPCR support scripts

This directory contains qPCR support scripts used for manuscript-associated wet-lab analyses.

| Script | Purpose |
|---|---|
| `USC_differentiation_qPCR.R` | Processes qPCR exports for USC differentiation-associated markers. |
| `FBS_vs_HS_qPCR.R` | Processes qPCR exports comparing FBS and human-serum conditions. |

These scripts require local QuantStudio export workbooks. The workbooks are not tracked in Git because they are raw/generated experimental files.

Expected usage:

1. Place the relevant QuantStudio export workbook next to the script or edit the script-level `file_path` variables.
2. Run the script in R.
3. Inspect the generated workbook outputs locally.

The qPCR scripts are support code for the wet-lab panels and are not part of the single-cell `run_revision_pipeline.R` master workflow.
