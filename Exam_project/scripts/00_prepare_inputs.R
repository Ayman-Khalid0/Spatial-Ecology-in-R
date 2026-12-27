# ============================================================
# Script: 00_prepare_inputs.R
# Purpose: Build the study area, the 10 m grid template and the
#          clipped land-use polygons from the raw data
# Existing files are kept: delete one to rebuild it.
# ============================================================

library(terra)

if (!dir.exists("scripts")) stop("Set the working directory to the project folder.")
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

# 1. Study area: longitude/latitude rectangle projected to UTM 32N
f_area <- "data/processed/study_area.gpkg"
if (!file.exists(f_area)) {
  box <- as.polygons(ext(11.15, 11.55, 44.35, 44.65), crs = "EPSG:4326")
  box$id <- 1
  writeVector(project(box, "EPSG:32632"), f_area)
}
study_area <- vect(f_area)

# 2. Empty 10 m grid, aligned to the Sentinel-2 pixel grid
f_grid <- "data/processed/study_area_grid_template.tif"
if (!file.exists(f_grid)) {
  e <- round(as.vector(ext(study_area)) / 10) * 10
  template <- rast(ext(e), resolution = 10, crs = "EPSG:32632")
  values(template) <- NA_real_
  writeRaster(template, f_grid, datatype = "FLT4S")
}

# 3. Land-use polygons clipped to the study area
f_lu <- "data/processed/landuse_pilot.gpkg"
if (!file.exists(f_lu)) {
  raw <- list.files("data/raw/landuse_2020", pattern = "2020_ETRS89\\.shp$",
                    recursive = TRUE, full.names = TRUE)
  if (length(raw) != 1) stop("Raw land-use shapefile not found.")
  area_lu <- project(study_area, crs(vect(raw, proxy = TRUE)))
  lu <- crop(makeValid(vect(raw, extent = ext(area_lu))), area_lu)
  # Level-1 class = first digit of the four-digit land-use code
  lu$COD_1 <- as.integer(substr(as.character(lu$COD_TOT), 1, 1))
  writeVector(lu, f_lu)
}

cat("Study area (km2):", expanse(study_area, unit = "km", transform = FALSE), "\n")
cat("Grid cells:", ncell(rast(f_grid)), " (expected 11213748)\n")
