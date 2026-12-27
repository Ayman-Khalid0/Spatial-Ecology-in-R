# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 02_ndvi_data_preparation.R
# Purpose: Final NDVI data preparation and quality control
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Project configuration
# ------------------------------------------------------------

if (!dir.exists("scripts")) stop("Set the working directory to the project folder.")

dir.create("tables", showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load corrected NDVI rasters clipped to study area
# ------------------------------------------------------------

ndvi_files <- c(
  "data/processed/ndvi_corrected_studyarea/NDVI_studyarea_20200228.tif",
  "data/processed/ndvi_corrected_studyarea/NDVI_studyarea_20200523.tif",
  "data/processed/ndvi_corrected_studyarea/NDVI_studyarea_20200821.tif",
  "data/processed/ndvi_corrected_studyarea/NDVI_studyarea_20201109.tif"
)

if (!all(file.exists(ndvi_files))) {
  stop("One or more study-area NDVI rasters are missing.")
}

ndvi_stack <- rast(ndvi_files)

names(ndvi_stack) <- c(
  "February", "May", "August", "November"
)

# ------------------------------------------------------------
# 3. Geometry validation
# ------------------------------------------------------------

print(ndvi_stack)

for (i in 2:nlyr(ndvi_stack)) {
  if (!compareGeom(
    ndvi_stack[[1]],
    ndvi_stack[[i]],
    stopOnError = FALSE
  )) {
    stop("NDVI rasters are not perfectly aligned.")
  }
}

if (!all(res(ndvi_stack) == c(10, 10))) {
  stop("Unexpected raster resolution.")
}

cat("\nAll four rasters have matching geometry.\n")

# ------------------------------------------------------------
# 4. NDVI statistical quality control
# ------------------------------------------------------------

ndvi_statistics <- global(
  ndvi_stack,
  c("mean", "sd", "min", "max"),
  na.rm = TRUE
)

cat("\nNDVI statistics:\n")
print(ndvi_statistics)

if (any(ndvi_statistics[, "min"] < -1, na.rm = TRUE) ||
    any(ndvi_statistics[, "max"] > 1, na.rm = TRUE)) {
  stop("NDVI values outside [-1, 1] detected.")
}

write.csv(
  as.data.frame(ndvi_statistics),
  "tables/NDVI_corrected_temporal_statistics.csv",
  row.names = TRUE
)

# ------------------------------------------------------------
# 5. Valid-pixel coverage
# ------------------------------------------------------------

valid_pixels <- global(
  !is.na(ndvi_stack),
  "sum",
  na.rm = TRUE
)

total_pixels <- ncell(ndvi_stack[[1]])

coverage_table <- data.frame(
  Date = c(
    "2020-02-28",
    "2020-05-23",
    "2020-08-21",
    "2020-11-09"
  ),
  Valid_Pixels = as.numeric(valid_pixels[, 1])
)

# Denominator: cells inside the study-area polygon, not the whole rectangle
study_area <- vect("data/processed/study_area.gpkg")
study_cells <- as.numeric(
  global(rasterize(study_area, ndvi_stack[[1]], field = 1), "sum", na.rm = TRUE)[1, 1]
)

coverage_table$Coverage_Percent <-
  coverage_table$Valid_Pixels / study_cells * 100

# ------------------------------------------------------------
# 6. Common valid footprint
# ------------------------------------------------------------

common_valid <- app(
  !is.na(ndvi_stack),
  fun = all
)

common_count <- as.numeric(
  global(common_valid, "sum", na.rm = TRUE)[1, 1]
)

common_coverage <- common_count / study_cells * 100

coverage_table <- rbind(
  coverage_table,
  data.frame(
    Date = "Common footprint",
    Valid_Pixels = common_count,
    Coverage_Percent = common_coverage
  )
)

ndvi_common <- ifel(
  common_valid,
  ndvi_stack,
  NA
)

# ------------------------------------------------------------
# 7. Save outputs
# ------------------------------------------------------------

write.csv(
  coverage_table,
  "tables/NDVI_valid_pixel_coverage.csv",
  row.names = FALSE
)

writeRaster(
  ndvi_common,
  "data/processed/NDVI_common_footprint.tif",
  overwrite = TRUE
)

# ------------------------------------------------------------
# 8. Final quality-control report
# ------------------------------------------------------------

cat("\nValid-pixel coverage:\n")
print(coverage_table)

cat("\nTotal raster cells:", total_pixels, "\n")
cat("Common valid pixels:", common_count, "\n")

cat(
  "Common footprint coverage:",
  round(common_coverage, 3), "%\n"
)

cat("\nNDVI DATA PREPARATION COMPLETED SUCCESSFULLY.\n")

