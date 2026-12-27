# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 03_temporal_analysis.R
# Purpose: Temporal NDVI statistics and consecutive change analysis
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Load prepared NDVI data
# ------------------------------------------------------------

source("scripts/02_ndvi_data_preparation.R")

if (!exists("ndvi_common")) {
  stop("Common-footprint NDVI data were not created.")
}

if (nlyr(ndvi_common) != 4) {
  stop("Expected four NDVI layers.")
}

names(ndvi_common) <- c(
  "February", "May", "August", "November"
)

dates <- c(
  "2020-02-28",
  "2020-05-23",
  "2020-08-21",
  "2020-11-09"
)

# ------------------------------------------------------------
# 2. Descriptive statistics
# ------------------------------------------------------------

ndvi_stats <- global(
  ndvi_common,
  fun = c("min", "max", "mean", "sd"),
  na.rm = TRUE
)

valid_counts <- global(
  !is.na(ndvi_common),
  fun = "sum",
  na.rm = TRUE
)

temporal_stats <- data.frame(
  Date = dates,
  Valid_Pixels = as.numeric(valid_counts[, 1]),
  ndvi_stats
)

write.csv(
  temporal_stats,
  "tables/NDVI_temporal_statistics.csv",
  row.names = FALSE
)

cat("\nTEMPORAL NDVI STATISTICS:\n")
print(temporal_stats)

# ------------------------------------------------------------
# 3. Calculate consecutive temporal differences
# ------------------------------------------------------------

change_periods <- list(
  "May_minus_February" =
    ndvi_common[["May"]] - ndvi_common[["February"]],

  "August_minus_May" =
    ndvi_common[["August"]] - ndvi_common[["May"]],

  "November_minus_August" =
    ndvi_common[["November"]] - ndvi_common[["August"]]
)

# ------------------------------------------------------------
# 4. Save change rasters and calculate statistics
# ------------------------------------------------------------

change_stats <- list()

for (period in names(change_periods)) {

  change_raster <- change_periods[[period]]

  names(change_raster) <- paste0("Change_", period)

  output_file <- paste0(
    "data/processed/NDVI_change_",
    period,
    ".tif"
  )

  writeRaster(
    change_raster,
    output_file,
    overwrite = TRUE
  )

  stats <- global(
    change_raster,
    fun = c("min", "max", "mean", "sd"),
    na.rm = TRUE
  )

  change_stats[[period]] <- data.frame(
    Period = period,
    Valid_Pixels = as.numeric(
      global(!is.na(change_raster), "sum", na.rm = TRUE)[1, 1]
    ),
    stats
  )
}

change_table <- do.call(rbind, change_stats)
rownames(change_table) <- NULL

write.csv(
  change_table,
  "tables/NDVI_temporal_change_statistics.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Final results
# ------------------------------------------------------------

cat("\nCONSECUTIVE NDVI CHANGE STATISTICS:\n")
print(change_table)

cat("\nSaved change rasters:\n")
cat("1. February to May\n")
cat("2. May to August\n")
cat("3. August to November\n")

cat("\nTEMPORAL ANALYSIS COMPLETED SUCCESSFULLY.\n")

