
# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 09_temporal_change_distributions.R
# Purpose: Distribution analysis of temporal NDVI differences
# ============================================================

library(terra)
library(ggplot2)
library(dplyr)
library(tidyr)
library(viridis)

# ------------------------------------------------------------
# 1. Load corrected temporal difference rasters
# ------------------------------------------------------------

change_files <- c(
  "data/processed/NDVI_change_May_minus_February.tif",
  "data/processed/NDVI_change_August_minus_May.tif",
  "data/processed/NDVI_change_November_minus_August.tif"
)

change_labels <- c(
  "May - February",
  "August - May",
  "November - August"
)

change_rasters <- lapply(change_files, rast)

# Verify geometry
for (i in 2:length(change_rasters)) {
  if (!compareGeom(
    change_rasters[[1]],
    change_rasters[[i]],
    stopOnError = FALSE
  )) {
    stop("Temporal difference rasters have different geometries.")
  }
}

# Combine rasters into one multilayer object
change_stack <- rast(change_rasters)
names(change_stack) <- c(
  "May_February",
  "August_May",
  "November_August"
)

# ------------------------------------------------------------
# 2. Generate a common random sample
# ------------------------------------------------------------

set.seed(123)

sample_size <- 100000

sample_data <- spatSample(
  change_stack,
  size = sample_size,
  method = "random",
  na.rm = TRUE,
  as.df = TRUE
)

# Retain complete finite observations
sample_data <- sample_data[
  complete.cases(sample_data) &
    apply(sample_data, 1, function(x) all(is.finite(x))),
]

if (nrow(sample_data) < 1000) {
  stop("Insufficient common valid observations.")
}

cat("\nCommon sample size:", nrow(sample_data), "\n")

# ------------------------------------------------------------
# 3. Prepare long-format data
# ------------------------------------------------------------

hex_data <- sample_data %>%
  pivot_longer(
    cols = everything(),
    names_to = "Comparison",
    values_to = "NDVI_change"
  )

hex_data$Comparison <- factor(
  hex_data$Comparison,
  levels = c(
    "May_February",
    "August_May",
    "November_August"
  ),
  labels = change_labels
)

# ------------------------------------------------------------
# 4. Calculate descriptive statistics
# ------------------------------------------------------------

change_statistics <- hex_data %>%
  group_by(Comparison) %>%
  summarise(
    Sample_Size = n(),
    Mean = mean(NDVI_change),
    Median = median(NDVI_change),
    Standard_Deviation = sd(NDVI_change),
    Minimum = min(NDVI_change),
    Maximum = max(NDVI_change),
    Q25 = quantile(NDVI_change, 0.25),
    Q75 = quantile(NDVI_change, 0.75),
    .groups = "drop"
  )

cat("\nTEMPORAL NDVI CHANGE STATISTICS:\n")
print(change_statistics)

write.csv(
  change_statistics,
  "tables/NDVI_temporal_change_distribution_statistics.csv",
  row.names = FALSE
)

# ------------------------------------------------------------
# 5. Create comparative histograms
# ------------------------------------------------------------

p <- ggplot(
  hex_data,
  aes(x = NDVI_change)
) +
  geom_histogram(
    bins = 60,
    fill = "steelblue",
    colour = "white"
  ) +
  facet_wrap(
    ~Comparison,
    ncol = 1,
    scales = "fixed"
  ) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    colour = "red",
    linewidth = 0.7
  ) +
  labs(
    title = "Distribution of Temporal NDVI Changes",
    subtitle = paste(
      "Common random sample of",
      nrow(sample_data),
      "pixels across all three comparisons"
    ),
    x = "NDVI difference",
    y = "Number of sampled pixels",
    caption = paste(
      "Positive values indicate an NDVI increase;",
      "negative values indicate a decrease."
    )
  ) +
  theme_minimal(base_size = 12)

print(p)

# ------------------------------------------------------------
# 6. Save figure
# ------------------------------------------------------------

dir.create("figures", showWarnings = FALSE)
dir.create("tables", showWarnings = FALSE)

ggsave(
  "figures/NDVI_temporal_change_distributions.png",
  p,
  width = 10,
  height = 9,
  dpi = 300
)

cat("\nTemporal NDVI distribution analysis completed.\n")
