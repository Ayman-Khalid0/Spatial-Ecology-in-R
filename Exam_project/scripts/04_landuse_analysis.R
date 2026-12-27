# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 04_landuse_analysis.R
# Purpose: Compare NDVI across broad land-use categories
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Load corrected NDVI data
# ------------------------------------------------------------

source("scripts/02_ndvi_data_preparation.R")

names(ndvi_common) <- c(
  "February", "May", "August", "November"
)

# ------------------------------------------------------------
# 2. Load and inspect land-use polygons
# ------------------------------------------------------------

landuse <- vect("data/processed/landuse_pilot.gpkg")

if (!"COD_1" %in% names(landuse)) {
  stop("COD_1 field is missing from the land-use dataset.")
}

if (!"DESCR" %in% names(landuse)) {
  stop("DESCR field is missing from the land-use dataset.")
}

# Verify the expected five categories
category_codes <- sort(unique(landuse$COD_1))

if (!identical(as.integer(category_codes), 1:5)) {
  stop("Unexpected land-use category codes.")
}

# ------------------------------------------------------------
# 3. Reproject polygons to match the NDVI CRS
# ------------------------------------------------------------

landuse_projected <- project(
  landuse,
  crs(ndvi_common)
)

cat("\nLand-use CRS after reprojection:\n")
print(crs(landuse_projected))

# ------------------------------------------------------------
# 4. Rasterize land-use categories
# ------------------------------------------------------------

landuse_raster <- rasterize(
  landuse_projected,
  ndvi_common[[1]],
  field = "COD_1",
  background = NA
)

names(landuse_raster) <- "COD_1"

if (!compareGeom(
  landuse_raster,
  ndvi_common[[1]],
  stopOnError = FALSE
)) {
  stop("Land-use raster is not aligned with NDVI.")
}

writeRaster(
  landuse_raster,
  "data/processed/landuse_categories_10m.tif",
  overwrite = TRUE
)

# ------------------------------------------------------------
# 5. Define verified broad land-use categories
# ------------------------------------------------------------

landuse_labels <- data.frame(
  COD_1 = 1:5,
  Land_use = c(
    "Artificial surfaces",
    "Agricultural areas",
    "Forest and semi-natural areas",
    "Inland wetlands",
    "Water bodies and water-related areas"
  )
)

# Number of original polygons in each category
polygon_counts <- as.data.frame(
  table(landuse$COD_1)
)

names(polygon_counts) <- c(
  "COD_1", "Polygon_Count"
)

polygon_counts$COD_1 <- as.integer(
  as.character(polygon_counts$COD_1)
)

# ------------------------------------------------------------
# 6. Calculate mean NDVI by land-use category
# ------------------------------------------------------------

ndvi_by_landuse <- zonal(
  ndvi_common,
  landuse_raster,
  fun = "mean",
  na.rm = TRUE
)

names(ndvi_by_landuse)[1] <- "COD_1"
ndvi_by_landuse$COD_1 <- as.integer(
  ndvi_by_landuse$COD_1
)

# ------------------------------------------------------------
# 7. Calculate valid pixel counts by category
# ------------------------------------------------------------

valid_pixel_raster <- !is.na(ndvi_common[[1]])

names(valid_pixel_raster) <- "Valid_pixels"

pixel_counts <- zonal(
  valid_pixel_raster,
  landuse_raster,
  fun = "sum",
  na.rm = TRUE
)

names(pixel_counts) <- c(
  "COD_1", "Valid_Pixels"
)

pixel_counts$COD_1 <- as.integer(
  pixel_counts$COD_1
)

# ------------------------------------------------------------
# 8. Combine results
# ------------------------------------------------------------

ndvi_by_landuse <- merge(
  landuse_labels,
  ndvi_by_landuse,
  by = "COD_1",
  all.x = TRUE
)

ndvi_by_landuse <- merge(
  ndvi_by_landuse,
  polygon_counts,
  by = "COD_1",
  all.x = TRUE
)

ndvi_by_landuse <- merge(
  ndvi_by_landuse,
  pixel_counts,
  by = "COD_1",
  all.x = TRUE
)

ndvi_by_landuse <- ndvi_by_landuse[
  order(ndvi_by_landuse$COD_1),
]

# ------------------------------------------------------------
# 9. Save results
# ------------------------------------------------------------

write.csv(
  ndvi_by_landuse,
  "tables/NDVI_by_landuse.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 10. Final results
# ------------------------------------------------------------

cat("\nNDVI BY LAND-USE CATEGORY:\n")
print(ndvi_by_landuse)

cat("\nLand-use polygon counts:\n")
print(polygon_counts)

cat("\nLand-use analysis completed successfully.\n")

