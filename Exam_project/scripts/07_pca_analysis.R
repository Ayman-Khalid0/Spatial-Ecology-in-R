# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 07_pca_analysis.R
# Purpose: PCA of seasonal NDVI patterns
# ============================================================

library(terra)

# ------------------------------------------------------------
# 1. Load corrected common-footprint NDVI data
# ------------------------------------------------------------

source("scripts/02_ndvi_data_preparation.R")

names(ndvi_common) <- c(
  "February", "May", "August", "November"
)

dir.create("tables", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)
dir.create("data/processed", showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Generate reproducible random sample
# ------------------------------------------------------------

set.seed(123)

sample_size <- 100000

pca_sample <- spatSample(
  ndvi_common,
  size = sample_size,
  method = "random",
  na.rm = TRUE,
  as.df = TRUE
)

names(pca_sample) <- c(
  "February", "May", "August", "November"
)

# Remove any non-finite observations
pca_sample <- pca_sample[
  complete.cases(pca_sample) &
    apply(pca_sample, 1, function(x) all(is.finite(x))),
]

if (nrow(pca_sample) < 1000) {
  stop("Insufficient valid observations for PCA.")
}

cat("\nPCA sample size:", nrow(pca_sample), "\n")

# ------------------------------------------------------------
# 3. Perform Principal Component Analysis
# ------------------------------------------------------------

# Center variables without standardising.
# All four variables are NDVI measurements on the same scale.

pca_result <- prcomp(
  pca_sample,
  center = TRUE,
  scale. = FALSE
)

# ------------------------------------------------------------
# 4. Calculate explained variance
# ------------------------------------------------------------

pca_variance <- pca_result$sdev^2 /
  sum(pca_result$sdev^2) * 100

pca_variance_table <- data.frame(
  Component = paste0("PC", seq_along(pca_variance)),
  Explained_Variance_Percent = pca_variance,
  Cumulative_Variance_Percent = cumsum(pca_variance)
)

pca_variance_table[, -1] <- round(
  pca_variance_table[, -1],
  4
)

cat("\nPCA EXPLAINED VARIANCE:\n")
print(pca_variance_table)

write.csv(
  pca_variance_table,
  "tables/PCA_explained_variance.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Extract PCA loadings
# ------------------------------------------------------------

pca_loadings <- as.data.frame(
  pca_result$rotation
)

pca_loadings$Date <- rownames(
  pca_result$rotation
)

pca_loadings <- pca_loadings[
  , c("Date", paste0("PC", 1:4))
]

cat("\nPCA LOADINGS:\n")
print(pca_loadings)

write.csv(
  pca_loadings,
  "tables/PCA_loadings.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 6. Save PCA model
# ------------------------------------------------------------

saveRDS(
  pca_result,
  "data/processed/PCA_model_2020.rds"
)

# ------------------------------------------------------------
# 7. Project PCA model onto all common-footprint pixels
# ------------------------------------------------------------

cat("\nGenerating PCA component maps...\n")

pca_maps <- terra::predict(
  ndvi_common,
  pca_result,
  na.rm = TRUE
)

names(pca_maps) <- paste0("PC", 1:4)

# ------------------------------------------------------------
# 8. Save principal component rasters
# ------------------------------------------------------------

for (i in 1:4) {

  output_file <- paste0(
    "data/processed/PCA_PC",
    i,
    "_2020.tif"
  )

  writeRaster(
    pca_maps[[i]],
    output_file,
    overwrite = TRUE
  )

  cat("Saved:", output_file, "\n")
}

# ------------------------------------------------------------
# 9. PCA BIPLOT: PC1 vs PC2
# ------------------------------------------------------------

cat("\nGenerating PCA biplot...\n")

# Use a reproducible subset of observations for readability
set.seed(123)

biplot_size <- min(3000, nrow(pca_result$x))

biplot_indices <- sample(
  seq_len(nrow(pca_result$x)),
  size = biplot_size
)

# Extract PC scores for the selected observations
scores <- pca_result$x[
  biplot_indices,
  c("PC1", "PC2"),
  drop = FALSE
]

# Extract loading coefficients for PC1 and PC2
loadings_2d <- pca_result$rotation[
  ,
  c("PC1", "PC2"),
  drop = FALSE
]

# Scale loading arrows to fit the score plot.
# This is a visual scaling factor, not a statistical transformation.
arrow_scale <- 0.75 * max(abs(scores)) /
  max(abs(loadings_2d))

arrow_coordinates <- loadings_2d * arrow_scale

# Include both scores and arrow endpoints in plot limits
x_limits <- range(c(scores[, 1], arrow_coordinates[, 1])) * 1.08
y_limits <- range(c(scores[, 2], arrow_coordinates[, 2])) * 1.08

# Save biplot
png(
  "figures/PCA_biplot_PC1_PC2.png",
  width = 2400,
  height = 1800,
  res = 200
)

par(mar = c(5, 5, 4, 2))

plot(
  scores[, 1],
  scores[, 2],
  xlim = x_limits,
  ylim = y_limits,
  pch = 16,
  cex = 0.35,
  col = rgb(0.2, 0.2, 0.2, 0.15),
  xlab = paste0("PC1 (", round(pca_variance[1], 2), "%)"),
  ylab = paste0("PC2 (", round(pca_variance[2], 2), "%)"),
  main = "PCA Biplot: Seasonal NDVI Patterns"
)

abline(h = 0, v = 0, lty = 2, col = "grey60")

# Draw variable loading arrows
arrows(
  x0 = 0,
  y0 = 0,
  x1 = arrow_coordinates[, 1],
  y1 = arrow_coordinates[, 2],
  length = 0.10,
  angle = 20,
  lwd = 2,
  col = "red"
)

# Add acquisition-date labels
text(
  arrow_coordinates[, 1],
  arrow_coordinates[, 2],
  labels = rownames(loadings_2d),
  pos = 3,
  cex = 0.9,
  col = "darkred",
  font = 2
)

dev.off()

cat(
  "Saved: figures/PCA_biplot_PC1_PC2.png\n"
)

cat(
  "Observations displayed in biplot:",
  biplot_size,
  "\n"
)

# ------------------------------------------------------------
# 10Final Report
# ------------------------------------------------------------

cat("\nPCA sample observations:", nrow(pca_sample), "\n")

cat(
  "\nVariance explained by first two components:",
  round(sum(pca_variance[1:2]), 2),
  "%\n"
)

cat("\nPCA ANALYSIS COMPLETED SUCCESSFULLY.\n")

