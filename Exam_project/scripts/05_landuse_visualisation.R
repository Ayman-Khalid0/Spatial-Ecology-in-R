# ============================================================
# Project: Spatial and Temporal Patterns of Vegetation Greenness
# Script: 05_landuse_visualisation.R
# Purpose: Visualise seasonal NDVI variation by land-use category
# ============================================================

library(ggplot2)
library(tidyr)
library(dplyr)

# ------------------------------------------------------------
# 1. Prepare directories
# ------------------------------------------------------------

dir.create("figures", showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Load land-use NDVI results
# ------------------------------------------------------------

input_file <- "tables/NDVI_by_landuse.csv"

if (!file.exists(input_file)) {
  stop("NDVI_by_landuse.csv is missing. Run Script 04 first.")
}

ndvi_by_landuse <- read.csv(input_file)

required_columns <- c(
  "Land_use",
  "February",
  "May",
  "August",
  "November"
)

missing_columns <- setdiff(
  required_columns,
  names(ndvi_by_landuse)
)

if (length(missing_columns) > 0) {
  stop(
    paste(
      "Missing required columns:",
      paste(missing_columns, collapse = ", ")
    )
  )
}

if (anyNA(ndvi_by_landuse[, required_columns])) {
  stop("Missing NDVI values detected. Check Script 04 results.")
}

# ------------------------------------------------------------
# 3. Reshape data for visualisation
# ------------------------------------------------------------

ndvi_long <- ndvi_by_landuse %>%
  pivot_longer(
    cols = c(February, May, August, November),
    names_to = "Month",
    values_to = "Mean_NDVI"
  )

ndvi_long$Month <- factor(
  ndvi_long$Month,
  levels = c(
    "February", "May", "August", "November"
  )
)

landuse_order <- ndvi_by_landuse$Land_use

ndvi_long$Land_use <- factor(
  ndvi_long$Land_use,
  levels = landuse_order
)

# ------------------------------------------------------------
# 4. Create seasonal NDVI plot
# ------------------------------------------------------------

p <- ggplot(
  ndvi_long,
  aes(
    x = Month,
    y = Mean_NDVI,
    group = Land_use,
    colour = Land_use
  )
) +
  geom_line(linewidth = 1.1) +
  geom_point(size = 3) +
  scale_color_viridis_d(
    option = "D",
    end = 0.9,
    drop = FALSE
  ) +
  scale_x_discrete(drop = FALSE) +
  labs(
    title = "Seasonal NDVI Variation by Land-Use Category",
    subtitle = paste(
      "Bologna pilot area | Sentinel-2 acquisition dates, 2020"
    ),
    x = "Acquisition date",
    y = "Mean NDVI",
    colour = "Land-use category",
    caption = paste(
      "NDVI calculated using the common valid footprint.",
      "Four observations represent individual acquisition dates."
    )
  ) +
  guides(
    colour = guide_legend(
      nrow = 2,
      byrow = TRUE
    )
  ) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 14
    ),
    plot.subtitle = element_text(size = 11),
    legend.position = "bottom",
    legend.title = element_text(face = "bold"),
    axis.title = element_text(face = "bold"),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(
      size = 9,
      hjust = 0
    ),
    plot.margin = margin(15, 20, 15, 20)
  )

# ------------------------------------------------------------
# 5. Display and save plot
# ------------------------------------------------------------

print(p)

ggsave(
  filename = "figures/NDVI_by_landuse_seasonal.png",
  plot = p,
  width = 11,
  height = 7,
  dpi = 300,
  bg = "white"
)

cat("\nSeasonal land-use NDVI visualisation saved.\n")
cat("Output: figures/NDVI_by_landuse_seasonal.png\n")

