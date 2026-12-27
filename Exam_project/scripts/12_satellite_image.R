# ============================================================
# Script: 12_satellite_image.R
# Purpose: Crop four bands of the 23 May 2020 image to the study area
# ============================================================

library(terra)

if (!exists("sentinel_dir")) sentinel_dir <- "C:/Users/DELL/Downloads"

safe <- list.files(sentinel_dir, pattern = "MSIL2A_20200523.*SAFE$", full.names = TRUE)
if (length(safe) != 1) stop("Expected one .SAFE folder for 23 May 2020, found ", length(safe))

band_file <- function(b) {
  f <- list.files(safe, pattern = paste0("_", b, "_10m\\.jp2$"),
                  recursive = TRUE, full.names = TRUE)
  if (length(f) != 1) stop("Expected one file for ", b, ", found ", length(f))
  f
}
bands <- rast(sapply(c("B02", "B03", "B04", "B08"), band_file))
names(bands) <- c("blue", "green", "red", "nir")

study_area <- vect("data/processed/study_area.gpkg")
bands <- crop(bands, study_area)

writeRaster(bands, "data/processed/S2_bands_20200523.tif",
            datatype = "INT2U", overwrite = TRUE)
cat("Saved: data/processed/S2_bands_20200523.tif\n")
