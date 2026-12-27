# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Study area: Bologna, Italy
# Script: 01_setup.R
# Purpose: Initialise the project environment
# ============================================================

# Run from the project folder (no absolute path needed)
if (!dir.exists("scripts")) stop("Set the working directory to the project folder.")

# Required packages
packages <- c(
  "terra",
  "sf",
  "ggplot2",
  "dplyr",
  "tidyr",
  "viridis",
  "hexbin"
)

# Check installed packages
missing_packages <- packages[
  !packages %in% rownames(installed.packages())
]

if (length(missing_packages) > 0) {
  stop(
    "Install these packages before continuing: ",
    paste(missing_packages, collapse = ", ")
  )
}

# Load packages
invisible(
  lapply(packages, library, character.only = TRUE)
)

# Create required output directories if missing
dirs <- c(
  "figures",
  "tables",
  "data/processed",
  "reports"
)

for (dir in dirs) {
  if (!dir.exists(dir)) {
    dir.create(dir, recursive = TRUE)
  }
}

# Record software and package information
writeLines(
  capture.output(sessionInfo()),
  "reports/session_info.txt"
)

cat("Project environment initialised successfully.\n")
