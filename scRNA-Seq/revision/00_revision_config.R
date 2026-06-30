# =========================================================
# 00_revision_config.R
# Central configuration for the public revision pipeline
# Public defaults live here; local input paths can be set in
# 00_revision_config.local.R, which is ignored by Git.
# =========================================================

# project root:
# assumes this file lives in: scRNA-Seq/revision/00_revision_config.R
revision_dir <- normalizePath(getwd(), winslash = "/", mustWork = FALSE)

# if script is sourced from another working directory, try to recover
if (!file.exists(file.path(revision_dir, "00_revision_config.R"))) {
  candidate <- file.path(getwd(), "scRNA-Seq", "revision")
  if (file.exists(file.path(candidate, "00_revision_config.R"))) {
    revision_dir <- normalizePath(candidate, winslash = "/", mustWork = FALSE)
  }
}

project_dir <- normalizePath(file.path(revision_dir, "..", ".."), winslash = "/", mustWork = FALSE)
output_dir  <- file.path(revision_dir, "revision_outputs")

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---------------------------------------------------------
# helper functions
# ---------------------------------------------------------

make_output_dir <- function(...) {
  path <- file.path(output_dir, ...)
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

output_path <- function(...) {
  file.path(output_dir, ...)
}

require_input <- function(x, name = deparse(substitute(x))) {
  if (length(x) != 1 || is.na(x) || !nzchar(x)) {
    stop(
      paste0(
        "Input path '", name, "' is not set.\n",
        "Please create scRNA-Seq/revision/00_revision_config.local.R ",
        "and define the local input_paths entry before running the pipeline."
      ),
      call. = FALSE
    )
  }
  x
}

# ---------------------------------------------------------
# PUBLIC INPUT PATHS
# Fill these in on your own computer.
# These files are NOT expected to live in the GitHub repo.
# ---------------------------------------------------------

input_paths <- list(
  # uUSC raw matrix input
  uusc_matrix   = NA_character_,
  uusc_genes    = NA_character_,
  uusc_metadata = NA_character_,
  
  # chUSC raw matrix input
  chusc_matrix   = NA_character_,
  chusc_genes    = NA_character_,
  chusc_metadata = NA_character_,
  
  # healthy cartilage reference directory
  cartilage_reference_dir = NA_character_,
  
  # bulk RNA-seq differential expression tables
  bulk_osteo_deg   = NA_character_,
  bulk_chondro_deg = NA_character_
)

# Optional local override:
# Create scRNA-Seq/revision/00_revision_config.local.R on your own computer to
# define local input_paths. That file is ignored by Git and should not be
# committed.
local_config <- file.path(revision_dir, "00_revision_config.local.R")
if (file.exists(local_config)) {
  source(local_config)
  message("Loaded local config override: ", local_config)
}

message("Config loaded.")
message("revision_dir: ", revision_dir)
message("project_dir:  ", project_dir)
message("output_dir:   ", output_dir)
