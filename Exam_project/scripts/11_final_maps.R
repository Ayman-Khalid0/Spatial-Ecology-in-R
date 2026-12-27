# ============================================================
# Script: 11_final_maps.R
# Purpose: Final maps that no earlier script produced.
#          Replaces the four-date map made BEFORE the offset correction.
# ============================================================

library(terra)

ndvi <- rast("data/processed/NDVI_common_footprint.tif")
names(ndvi) <- c("28 February", "23 May", "21 August", "9 November")
landuse <- rast("data/processed/landuse_categories_10m.tif")
study_area <- vect("data/processed/study_area.gpkg")

png("figures/study_area_landuse.png", width = 2400, height = 1700, res = 220)
plot(landuse, type = "classes",
     col = c("#D55E00", "#F0E442", "#009E73", "#CC79A7", "#0072B2"),
     levels = c("Artificial", "Agricultural", "Forest / semi-natural",
                "Wetland", "Water-related"),
     main = "Study area and land use, Bologna", mar = c(3, 3, 3, 10))
lines(study_area, lwd = 2)
sbar(5000, "bottomleft", label = "5 km")
dev.off()

png("figures/NDVI_four_dates_final.png", width = 2400, height = 2200, res = 220)
plot(ndvi, range = c(-0.2, 1), fill_range = TRUE, col = hcl.colors(100, "viridis"))
dev.off()

png("figures/PCA_PC1_PC2_maps.png", width = 3000, height = 1500, res = 200)
par(mfrow = c(1, 2))
plot(rast("data/processed/PCA_PC1_2020.tif"), main = "PC1", col = hcl.colors(100, "viridis"))
plot(rast("data/processed/PCA_PC2_2020.tif"), main = "PC2", range = c(-0.8, 0.8),
     fill_range = TRUE, col = hcl.colors(100, "Blue-Red", rev = TRUE))
dev.off()
cat("Final maps saved.\n")
