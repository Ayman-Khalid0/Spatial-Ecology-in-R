# ============================================================
# Script: 02b_mask_to_study_area.R
# Purpose: Set NDVI pixels outside the study-area polygon to NA
# ============================================================

library(terra)

study_area <- vect("data/processed/study_area.gpkg")
in_dir  <- "data/processed/ndvi_corrected"
out_dir <- "data/processed/ndvi_corrected_studyarea"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

for (d in c("20200228", "20200523", "20200821", "20201109")) {
  ndvi <- rast(file.path(in_dir, paste0("NDVI_corrected_", d, ".tif")))
  mask(ndvi, study_area,
       filename = file.path(out_dir, paste0("NDVI_studyarea_", d, ".tif")),
       overwrite = TRUE)
  cat("Masked:", d, "\n")
}
