
# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 08_bivariate_mapping.R
# Purpose: Bivariate mapping of PCA components 1 and 2
# Method: Three quantile classes per PCA component
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Load PCA component rasters
# ------------------------------------------------------------

pc1 <- rast("data/processed/PCA_PC1_2020.tif")
pc2 <- rast("data/processed/PCA_PC2_2020.tif")

if (!compareGeom(pc1, pc2, stopOnError = FALSE)) {
  stop("PC1 and PC2 have different spatial geometries.")
}

# ------------------------------------------------------------
# 2. Create common valid footprint
# ------------------------------------------------------------

valid <- !is.na(pc1) & !is.na(pc2)

n_valid <- global(valid, "sum", na.rm = TRUE)[1, 1]

if (is.na(n_valid) || n_valid == 0) {
  stop("No common valid pixels found.")
}

# ------------------------------------------------------------
# 3. Calculate quantile thresholds
# ------------------------------------------------------------

pc1_values <- values(pc1, mat = FALSE)
pc2_values <- values(pc2, mat = FALSE)

pc1_values <- pc1_values[is.finite(pc1_values)]
pc2_values <- pc2_values[is.finite(pc2_values)]

pc1_breaks <- quantile(
  pc1_values,
  probs = c(0, 1/3, 2/3, 1),
  na.rm = TRUE
)

pc2_breaks <- quantile(
  pc2_values,
  probs = c(0, 1/3, 2/3, 1),
  na.rm = TRUE
)

if (any(diff(pc1_breaks) <= 0) ||
    any(diff(pc2_breaks) <= 0)) {
  stop("Quantile thresholds are not strictly increasing.")
}

cat("\nPC1 quantile thresholds:\n")
print(pc1_breaks)

cat("\nPC2 quantile thresholds:\n")
print(pc2_breaks)

# ------------------------------------------------------------
# 4. Classify both PCA components
# ------------------------------------------------------------

pc1_class <- classify(
  pc1,
  rcl = matrix(
    c(
      -Inf, pc1_breaks[2], 1,
      pc1_breaks[2], pc1_breaks[3], 2,
      pc1_breaks[3], Inf, 3
    ),
    ncol = 3,
    byrow = TRUE
  ),
  include.lowest = TRUE,
  right = FALSE
)

pc2_class <- classify(
  pc2,
  rcl = matrix(
    c(
      -Inf, pc2_breaks[2], 1,
      pc2_breaks[2], pc2_breaks[3], 2,
      pc2_breaks[3], Inf, 3
    ),
    ncol = 3,
    byrow = TRUE
  ),
  include.lowest = TRUE,
  right = FALSE
)

# ------------------------------------------------------------
# 5. Combine classes into nine bivariate categories
# ------------------------------------------------------------

# PC1 defines the row group and PC2 defines the column group.
# The resulting categories must range from 1 to 9.

bivariate <- (pc1_class - 1) * 3 + pc2_class

bivariate <- mask(bivariate, valid)

names(bivariate) <- "Bivariate_Class"

# Validate class values
class_values <- values(bivariate, mat = FALSE)
class_values <- class_values[is.finite(class_values)]

if (length(class_values) == 0 ||
    any(!class_values %in% 1:9)) {
  stop("Invalid bivariate classes. Expected values from 1 to 9.")
}

# ------------------------------------------------------------
# 6. Define bivariate colour scheme
# ------------------------------------------------------------

bivariate_colors <- c(
  "#e8e8e8", "#ace4e4", "#5ac8c8",
  "#dfb0d6", "#a5add3", "#5698b9",
  "#be64ac", "#8c62aa", "#3b4994"
)

# ------------------------------------------------------------
# 7. Create output directories and save classified raster
# ------------------------------------------------------------

dir.create("figures", showWarnings = FALSE, recursive = TRUE)
dir.create("tables", showWarnings = FALSE, recursive = TRUE)
dir.create("data/processed", showWarnings = FALSE, recursive = TRUE)

writeRaster(
  bivariate,
  "data/processed/PCA_bivariate_classes_2020.tif",
  overwrite = TRUE
)

# ------------------------------------------------------------
# 8. Save bivariate map
# ------------------------------------------------------------

png(
  "figures/PCA_bivariate_map_reproduced.png",
  width = 3600,
  height = 3000,
  res = 300
)

par(mar = c(4, 4, 4, 2))

plot(
  bivariate,
  col = bivariate_colors,
  type = "classes",
  breaks = seq(0.5, 9.5, by = 1),
  axes = TRUE,
  main = "Bivariate PCA Map: PC1 and PC2",
  plg = list(
  title = "Bivariate class",
  legend = paste0("PC1 ", rep(c("low", "mid", "high"), each = 3),
                  " / PC2 ", rep(c("low", "mid", "high"), times = 3)),
  cex = 0.8
  )
)

dev.off()

# ------------------------------------------------------------
# 9. Save bivariate classification legend
# ------------------------------------------------------------

png(
  "figures/PCA_bivariate_legend.png",
  width = 1200,
  height = 1200,
  res = 200
)

par(mar = c(5, 5, 4, 2))

plot(
  0, 0,
  type = "n",
  xlim = c(0.5, 3.5),
  ylim = c(0.5, 3.5),
  xlab = "PC1: Low to High",
  ylab = "PC2: Low to High",
  main = "Bivariate Colour Legend",
  xaxt = "n",
  yaxt = "n",
  asp = 1
)

axis(1, at = 1:3, labels = c("Low", "Medium", "High"))
axis(2, at = 1:3, labels = c("Low", "Medium", "High"))

for (i in 1:3) {
  for (j in 1:3) {
    rect(
      i - 0.5, j - 0.5,
      i + 0.5, j + 0.5,
      col = bivariate_colors[(i - 1) * 3 + j],
      border = "white",
      lwd = 2
    )
  }
}

dev.off()

# ------------------------------------------------------------
# 10. Save classification statistics
# ------------------------------------------------------------

class_counts <- as.data.frame(freq(bivariate))

write.csv(
  class_counts,
  "tables/PCA_bivariate_class_counts.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 11. Final validation
# ------------------------------------------------------------

cat("\nCommon valid pixels:", n_valid, "\n")

cat("\nBivariate class range:\n")
print(range(class_values))

cat("\nBivariate class frequencies:\n")
print(class_counts)

cat("\nBivariate PCA mapping completed successfully.\n")
