# Master script for the public revision pipeline

source(file.path("scRNA-Seq", "revision", "00_revision_config.R"))
source(file.path("scRNA-Seq", "revision", "00_revision_style_and_utils.R"))

scripts_to_run <- c(
  "01_uUSC_revision_pipeline.R",
  "02_uUSC_annotation_and_developmental_potential.R",
  "03_chondrogenic_USC_revision_pipeline.R",
  "04_cartilage_reference_build_and_annotation.R",
  "05_integrate_uUSC_chUSC_and_map_to_reference.R",
  "06_chondrogenic_state_scores_and_artifact_checks.R",
  "07_pseudotime_revision.R",
  "08_revision_singlecell_figure_support.R",
  "09_marker_pipeline.R",
  "10_pseudotime_epithelial_subset.R",
  "11_pseudotime_epithelial_reintegrated.R",
  "12_cdh1_dynamics.R",
  "13_deg_supplementary_table.R",
  "14_atlas_mapping_probabilistic.R"
)

for (script_name in scripts_to_run) {
  script_path <- file.path("scRNA-Seq", "revision", script_name)
  message("Running: ", script_path)
  source(script_path)
}
