
library(terra)

# --------------------------------------------------
# 1. Input and output directories
# --------------------------------------------------

# EDIT THIS LINE if the .SAFE folders are moved
download_dir <- "C:/Users/DELL/Downloads"
output_dir <- "data/processed/ndvi_corrected"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
# Load geometry-only study-area grid template.
# Its pixel values are NA and are never used as NDVI observations.
template <- rast(
  "data/processed/study_area_grid_template.tif"
)
# --------------------------------------------------
# 2. Sentinel-2 acquisition dates
# --------------------------------------------------

dates <- c("20200228", "20200523", "20200821", "20201109")

# SCL classes excluded:
# 0 No data, 1 Saturated/defective,
# 3 Cloud shadow, 8/9 Clouds, 10 Cirrus, 11 Snow/ice
bad_classes <- c(0, 1, 3, 8, 9, 10, 11)

# --------------------------------------------------
# 3. Process each SAFE product
# --------------------------------------------------

for (date in dates) {

  cat("\nProcessing:", date, "\n")

  safe_dirs <- list.dirs(
    download_dir,
    recursive = FALSE,
    full.names = TRUE
  )

  # Match the acquisition date only, not the processing date
  safe <- safe_dirs[grepl(paste0("MSIL2A_", date), basename(safe_dirs))]

  if (length(safe) != 1) {
    stop(paste("Could not identify exactly one SAFE folder for", date))
  }

  files <- list.files(
    safe,
    pattern = "\\.jp2$",
    recursive = TRUE,
    full.names = TRUE
  )

  red_file <- files[grepl("_B04_10m\\.jp2$", files)]
  nir_file <- files[grepl("_B08_10m\\.jp2$", files)]
  scl_file <- files[grepl("_SCL_20m\\.jp2$", files)]

  if (length(red_file) != 1 ||
      length(nir_file) != 1 ||
      length(scl_file) != 1) {
    stop(paste("Missing or duplicated bands for", date))
  }

  # Read bands
  red_dn <- rast(red_file)
  nir_dn <- rast(nir_file)
  scl <- rast(scl_file)

  if (!compareGeom(red_dn, nir_dn)) {
    stop(paste("Red and NIR geometry mismatch:", date))
  }

  # Apply Sentinel-2 baseline 05.00 BOA offset
  red <- (red_dn - 1000) / 10000
  nir <- (nir_dn - 1000) / 10000

  # Resample SCL to 10 m using nearest neighbour
  scl10 <- resample(scl, red, method = "near")

  # Create cloud and invalid-pixel mask
  bad <- scl10 == bad_classes[1]

  for (cl in bad_classes[-1]) {
    bad <- bad | (scl10 == cl)
  }

  # Calculate corrected NDVI
  denominator <- nir + red

  valid <- (red > 0) & (nir > 0) &
           (denominator > 0) & (!bad)

  ndvi <- ifel(
    valid,
    (nir - red) / denominator,
    NA
  )

  ndvi <- ifel(
    ndvi >= -1 & ndvi <= 1,
    ndvi,
    NA
  )

  # Crop and align to the existing study-area template
  ndvi <- crop(ndvi, ext(template), snap = "near")

  if (!compareGeom(ndvi, template, stopOnError = FALSE)) {
    ndvi <- resample(ndvi, template, method = "bilinear")
  }

  names(ndvi) <- paste0("NDVI_", date)

  # Save corrected raster
  output_file <- file.path(
    output_dir,
    paste0("NDVI_corrected_", date, ".tif")
  )

  writeRaster(ndvi, output_file, overwrite = TRUE)

  # Print quality-control statistics
  cat("Saved:", output_file, "\n")
  print(global(
    ndvi,
    c("mean", "sd", "min", "max"),
    na.rm = TRUE
  ))

  cat("Geometry matches template:",
      compareGeom(ndvi, template), "\n")
}

cat("\nALL FOUR DATES PROCESSED.\n")
