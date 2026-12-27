# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 06_spatial_variability.R
# Purpose: Calculate and visualise local May NDVI variability
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Load corrected common-footprint NDVI
# ------------------------------------------------------------

source("scripts/02_ndvi_data_preparation.R")

may_ndvi <- ndvi_common[[2]]

if (is.null(may_ndvi)) {
  stop("Corrected May NDVI layer was not found.")
}

dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)
dir.create("data/processed", showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Calculate local standard deviation
# ------------------------------------------------------------

# Each raster cell represents 10 m x 10 m.
# 3 x 3 window: approximately 30 m x 30 m.
# 7 x 7 window: approximately 70 m x 70 m.

window_3 <- matrix(1, nrow = 3, ncol = 3)
window_7 <- matrix(1, nrow = 7, ncol = 7)

sd_3 <- focal(
  may_ndvi,
  w = window_3,
  fun = sd,
  na.rm = FALSE,
  fill = NA
)

sd_7 <- focal(
  may_ndvi,
  w = window_7,
  fun = sd,
  na.rm = FALSE,
  fill = NA
)

names(sd_3) <- "Local_SD_3x3"
names(sd_7) <- "Local_SD_7x7"

# ------------------------------------------------------------
# 3. Check spatial compatibility
# ------------------------------------------------------------

if (!compareGeom(
  may_ndvi,
  sd_3,
  stopOnError = FALSE
)) {
  stop("3x3 variability raster has incorrect geometry.")
}

if (!compareGeom(
  may_ndvi,
  sd_7,
  stopOnError = FALSE
)) {
  stop("7x7 variability raster has incorrect geometry.")
}

# ------------------------------------------------------------
# 4. Save corrected local SD rasters
# ------------------------------------------------------------

writeRaster(
  sd_3,
  "data/processed/NDVI_local_SD_3x3_corrected.tif",
  overwrite = TRUE
)

writeRaster(
  sd_7,
  "data/processed/NDVI_local_SD_7x7_corrected.tif",
  overwrite = TRUE
)

# ------------------------------------------------------------
# 5. Calculate descriptive statistics
# ------------------------------------------------------------

get_sd_statistics <- function(x, window_name) {

  values <- global(
    x,
    fun = c("mean", "sd", "min", "max"),
    na.rm = TRUE
  )

  valid_count <- global(
    !is.na(x),
    fun = "sum",
    na.rm = TRUE
  )[1, 1]

  data.frame(
    Window = window_name,
    Valid_Pixels = as.numeric(valid_count),
    Mean_local_SD = values[1, "mean"],
    SD_local_SD = values[1, "sd"],
    Minimum = values[1, "min"],
    Maximum = values[1, "max"]
  )
}

variability_stats <- rbind(
  get_sd_statistics(sd_3, "3x3"),
  get_sd_statistics(sd_7, "7x7")
)

cat("\nLOCAL SPATIAL VARIABILITY STATISTICS:\n")
print(variability_stats)

write.csv(
  variability_stats,
  "tables/NDVI_local_variability_statistics.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Create two-panel spatial variability map
# ------------------------------------------------------------

png(
  "figures/NDVI_local_spatial_variability_corrected.png",
  width = 3000,
  height = 1500,
  res = 200
)

par(
  mfrow = c(1, 2),
  mar = c(3, 3, 4, 5)
)

plot(
  sd_3,
  main = "Local NDVI SD: 3 x 3 window",
  col = hcl.colors(100, "YlOrRd"),
  axes = TRUE
)

plot(
  sd_7,
  main = "Local NDVI SD: 7 x 7 window",
  col = hcl.colors(100, "YlOrRd"),
  axes = TRUE
)

dev.off()

# ------------------------------------------------------------
# 7. Final report
# ------------------------------------------------------------

cat("\nCorrected local variability rasters saved:\n")
cat("3x3 window: NDVI_local_SD_3x3_corrected.tif\n")
cat("7x7 window: NDVI_local_SD_7x7_corrected.tif\n")

cat("\nSpatial variability analysis completed successfully.\n")

