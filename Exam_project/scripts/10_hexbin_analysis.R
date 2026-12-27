
# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 10_hexbin_analysis.R
# Purpose: Bivariate hexagonal analysis of August and November NDVI
# ============================================================

library(terra)
library(ggplot2)
library(hexbin)
library(viridis)

# ------------------------------------------------------------
# 1. Load corrected common-footprint NDVI data
# ------------------------------------------------------------

source("scripts/02_ndvi_data_preparation.R")

names(ndvi_common) <- c(
  "February", "May", "August", "November"
)

# Extract August and November
ndvi_august <- ndvi_common[[3]]
ndvi_november <- ndvi_common[[4]]

# Verify spatial alignment
if (!compareGeom(
  ndvi_august,
  ndvi_november,
  stopOnError = FALSE
)) {
  stop("August and November rasters are not aligned.")
}

# ------------------------------------------------------------
# 2. Create paired raster dataset
# ------------------------------------------------------------

paired <- c(ndvi_august, ndvi_november)

names(paired) <- c("August", "November")

# ------------------------------------------------------------
# 3. Generate reproducible random sample
# ------------------------------------------------------------

set.seed(123)

sample_size <- 100000

sample_data <- spatSample(
  paired,
  size = sample_size,
  method = "random",
  na.rm = TRUE,
  as.df = TRUE
)

sample_data <- sample_data[
  complete.cases(sample_data) &
    apply(sample_data, 1, function(x) all(is.finite(x))),
]

if (nrow(sample_data) < 1000) {
  stop("Insufficient valid paired observations.")
}

cat("\nValid paired observations:", nrow(sample_data), "\n")

# ------------------------------------------------------------
# 4. Calculate relationship statistics
# ------------------------------------------------------------

correlation <- cor(
  sample_data$August,
  sample_data$November,
  method = "pearson"
)

mean_difference <- mean(
  sample_data$November - sample_data$August
)

statistics <- data.frame(
  Sample_Size = nrow(sample_data),
  Pearson_Correlation = correlation,
  Mean_NDVI_Difference = mean_difference,
  Mean_August_NDVI = mean(sample_data$August),
  Mean_November_NDVI = mean(sample_data$November)
)

cat("\nAUGUST-NOVEMBER NDVI STATISTICS:\n")
print(statistics)

dir.create("tables", showWarnings = FALSE)
dir.create("figures", showWarnings = FALSE)

write.csv(
  statistics,
  "tables/NDVI_hexbin_August_November_statistics.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Create 2D hexagonal binning plot
# ------------------------------------------------------------

p <- ggplot(
  sample_data,
  aes(x = August, y = November)
) +
  geom_hex(bins = 60) +
  scale_fill_viridis_c(
    option = "C",
    trans = "log10",
    name = "Pixel count"
  ) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    colour = "red",
    linewidth = 0.8
  ) +
  coord_equal() +
  labs(
    title = "August vs November NDVI",
    subtitle = paste(
      "Hexagonal binning of",
      nrow(sample_data),
      "paired raster-cell observations"
    ),
    x = "August NDVI",
    y = "November NDVI",
    caption = paste(
      "Dashed red line: equal NDVI values on both dates.",
      "Pixels below the line have lower November NDVI."
    )
  ) +
  theme_minimal(base_size = 12)

print(p)

# ------------------------------------------------------------
# 6. Save figure
# ------------------------------------------------------------

ggsave(
  "figures/NDVI_hexbin_August_November.png",
  p,
  width = 9,
  height = 7,
  dpi = 300
)

cat("\n2D hexbin analysis completed successfully.\n")
cat("Sample size:", nrow(sample_data), "\n")
