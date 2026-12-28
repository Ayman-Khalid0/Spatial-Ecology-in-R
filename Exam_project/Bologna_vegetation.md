Vegetation greenness and land use around Bologna in 2020
================
Ayman Said
2026-1-27

<img src="cover.jpg" alt="The project in one image: satellite images, greenness, land use and result" width="100%">

**The project in four sentences**

- I measured how green the area around Bologna was on four dates in
  2020, using Sentinel-2 images.
- Forest was the greenest land use on every date, and artificial
  surfaces changed the least.
- Five broad land-use classes explain at most 26% of the greenness
  pattern, and 72 detailed classes at most 41%.
- Land use matters, but more than half of the variation is inside the
  classes.

**Contents**

1.  [Introduction](#1-introduction)
2.  [Preparing the data](#2-preparing-the-data)
3.  [Greenness in time](#3-greenness-in-time)
4.  [Greenness and land use](#4-greenness-and-land-use): the main result
5.  [Spatial patterns](#5-spatial-patterns)
6.  [A species: where is a wild flower
    recorded?](#6-a-species-where-is-a-wild-flower-recorded)
7.  [Conclusions](#7-conclusions)
8.  [Data and reproducibility](#8-data-and-reproducibility)
9.  [References](#9-references)

# 1 Introduction

> **In this part:** the question, the place and the data.

## 1.1 Question

**How did vegetation greenness differ between land-use types on four
dates in 2020 around Bologna, and how much of the greenness pattern does
land use explain?**

Greenness is measured with the Normalised Difference Vegetation Index
(NDVI; Tucker, 1979), which compares the near infrared light reflected
by leaves with the red light they absorb:

$$NDVI = \frac{NIR - Red}{NIR + Red}$$

The four images are four separate observations. They are not continuous
monitoring of the year.

## 1.2 Packages

``` r
library(terra)     # raster and vector data
library(ggplot2)   # graphs
library(viridis)   # colour-blind friendly palettes
library(hexbin)    # hexagon binning
library(imageRy)   # course package: ridgeline plots and multiframes

terraOptions(progress = 0)   # no progress bars in the report
```

## 1.3 Study area and data

The study area is a rectangle of about 1061 km² that covers the city of
Bologna, the Po Plain to the north and the first Apennine hills to the
south.

| Data | Source | Use |
|:---|:---|:---|
| Sentinel-2 Level-2A, tile T32TPQ, baseline 05.00 | Copernicus | Red (B04) and NIR (B08) at 10 m, scene classification (SCL) at 20 m |
| Detailed land use 2020 | Regione Emilia-Romagna | Five broad land-use classes |
| Plant observations, 2018 to 2022 | GBIF | Where a wild flower is recorded |

Images: 28 February, 23 May, 21 August and 9 November 2020.

``` r
study_area <- vect("data/processed/study_area.gpkg")
landuse    <- rast("data/processed/landuse_categories_10m.tif")

classes <- c("Artificial", "Agricultural", "Forest / semi-natural",
             "Wetland", "Water-related")
class_colours <- c("#D55E00", "#F0E442", "#009E73", "#CC79A7", "#0072B2")

plot(landuse, type = "classes", col = class_colours, levels = classes,
     main = "Land use 2020", mar = c(3, 3, 3, 10))
lines(study_area, lwd = 2)
sbar(5000, "bottomleft", label = "5 km")
```

<img src="Bologna_vegetation_files/figure-gfm/landuse-map-1.png" alt="" style="display: block; margin: auto;" />

“Water-related” includes vegetated river beds, not only open water, so a
fairly high NDVI is expected there.

## 1.4 The satellite image

Sentinel-2 measures light that we cannot see. The same image is shown
twice: on the left as our eyes would see it, and on the right with the
near infrared (NIR) band on the red channel.

``` r
bands <- rast("data/processed/S2_bands_20200523.tif")   # blue, green, red, nir

im.multiframe(1, 2)
plotRGB(bands, r = 3, g = 2, b = 1, stretch = "lin", maxcell = 2e6,
        main = "Natural colours, 23 May 2020", mar = c(1, 1, 3, 1))
lines(study_area, col = "white", lwd = 2)
plotRGB(bands, r = 4, g = 3, b = 2, stretch = "lin", maxcell = 2e6,
        main = "False colours: NIR on red", mar = c(1, 1, 3, 1))
lines(study_area, col = "white", lwd = 2)
```

<img src="Bologna_vegetation_files/figure-gfm/satellite-image-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** healthy leaves reflect a lot of near infrared light,
so on the right dense vegetation is red. The wooded hills in the south
are almost entirely red, the northern plain is a mosaic of red and pale
fields, and the city, roads and industrial areas are blue-green. The
white line is the study area.

# 2 Preparing the data

> **In this part:** how a satellite image becomes a map of greenness.

This step needs the original images, so the code is shown here but run
in `scripts/02_corrected_ndvi_preparation.R`.

``` r
# Baseline 05.00 stores reflectance as DN = reflectance * 10000 + 1000
red <- (red_dn - 1000) / 10000
nir <- (nir_dn - 1000) / 10000

# Scene classification: 20 m to 10 m, nearest neighbour because classes are labels
scl10 <- resample(scl, red, method = "near")

# Remove no data, defective, cloud shadow, clouds, cirrus and snow
bad  <- scl10 %in% c(0, 1, 3, 8, 9, 10, 11)
ndvi <- ifel(!bad & red > 0 & nir > 0, (nir - red) / (nir + red), NA)
```

The offset matters. Subtracting 1000 does not change `NIR - Red`, but it
makes `NIR + Red` smaller. Without the correction NDVI is too close to
zero.

``` r
files <- paste0("data/processed/ndvi_corrected_studyarea/NDVI_studyarea_",
                c("20200228", "20200523", "20200821", "20201109"), ".tif")
ndvi <- rast(files)
months <- c("February", "May", "August", "November")
names(ndvi) <- months

# Keep only pixels that are valid on all four dates
valid <- app(!is.na(ndvi), fun = all)
ndvi  <- mask(ndvi, valid, maskvalues = c(0, NA))

study_cells <- global(rasterize(study_area, valid, field = 1), "sum", na.rm = TRUE)[1, 1]
valid_cells <- global(valid, "sum", na.rm = TRUE)[1, 1]
coverage    <- 100 * valid_cells / study_cells
```

Pixels valid on all four dates cover **99.59%** of the study area.

# 3 Greenness in time

> **In this part:** which date is the greenest, and where greenness
> changes.

## 3.1 Four dates

``` r
plot(ndvi, range = c(-0.2, 1), fill_range = TRUE, col = viridis(100))
```

<img src="Bologna_vegetation_files/figure-gfm/ndvi-maps-1.png" alt="" style="display: block; margin: auto;" />

``` r
ndvi_stats <- global(ndvi, c("mean", "sd"), na.rm = TRUE)
knitr::kable(ndvi_stats, digits = 3, caption = "NDVI on each date, all valid pixels")
```

|          |  mean |    sd |
|----------|------:|------:|
| February | 0.479 | 0.241 |
| May      | 0.621 | 0.258 |
| August   | 0.495 | 0.274 |
| November | 0.449 | 0.246 |

NDVI on each date, all valid pixels

**Interpretation:** mean NDVI was highest in May (0.62) and lowest in
November (0.45).

### 3.1.1 Distribution of values

A ridgeline plot shows the whole distribution on each date, not only the
mean. A regular sample of about 100,000 pixels keeps it fast.

``` r
ndvi_small <- spatSample(ndvi, 100000, method = "regular", as.raster = TRUE)
im.ridgeline(ndvi_small)
```

<img src="Bologna_vegetation_files/figure-gfm/ridgeline-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** February, August and November have two peaks: one
near 0.1 (little vegetation, such as buildings and bare soil) and one
much greener. In May the low peak almost disappears and most pixels are
close to 0.9, which suggests that many fields that are bare on the other
dates were covered by vegetation. A single mean hides this mixture.

## 3.2 Change between dates

``` r
change <- c(ndvi$May - ndvi$February,
            ndvi$August - ndvi$May,
            ndvi$November - ndvi$August)
names(change) <- c("May - February", "August - May", "November - August")

plot(change, nc = 3, range = c(-0.8, 0.8), fill_range = TRUE,
     axes = FALSE, mar = c(1, 1, 2, 5), col = hcl.colors(100, "Blue-Red", rev = TRUE))
```

<img src="Bologna_vegetation_files/figure-gfm/change-maps-1.png" alt="" style="display: block; margin: auto;" />

``` r
change_stats <- global(change, c("mean", "sd"), na.rm = TRUE)
knitr::kable(change_stats, digits = 3, caption = "NDVI change between consecutive dates")
```

|                   |   mean |    sd |
|-------------------|-------:|------:|
| May - February    |  0.142 | 0.249 |
| August - May      | -0.126 | 0.271 |
| November - August | -0.046 | 0.204 |

NDVI change between consecutive dates

**Interpretation:** blue means greener and red means less green than on
the earlier date. In all three comparisons the standard deviation is
larger than the mean change: many pixels changed far more than the
average, or in the opposite direction, so the regional mean hides most
of the change. The strongest changes form field-shaped patches on the
northern plain, while the city changes little.

## 3.3 August against November

``` r
# Random sample of pixels: one row per pixel, one column per date
set.seed(123)
s <- spatSample(ndvi, 100000, method = "random", na.rm = TRUE, as.df = TRUE)

r_aug_nov <- cor(s$August, s$November)

ggplot(s, aes(August, November)) +
  geom_hex(bins = 60) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  scale_fill_viridis(option = "mako", direction = -1, trans = "log10") +
  coord_equal() +
  labs(x = "August NDVI", y = "November NDVI", fill = "Pixels") +
  theme_minimal()
```

<img src="Bologna_vegetation_files/figure-gfm/hexbin-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** pixels that were green in August tended to be green
in November (Pearson r = 0.7). Points below the dashed line lost
greenness. The pixels gather in two dense groups, one with little
vegetation on both dates and one green on both dates. The wide spread
between them shows places that changed.

# 4 Greenness and land use

> **In this part:** the main result: how much land use explains.

## 4.1 Five broad classes

``` r
lu_mean <- zonal(ndvi, landuse, fun = "mean", na.rm = TRUE)
lu_sd   <- zonal(ndvi, landuse, fun = "sd",   na.rm = TRUE)
lu_n    <- zonal(ndvi[[1]] * 0 + 1, landuse, fun = "sum", na.rm = TRUE)[, 2]

lu_table <- data.frame(Class = classes, Pixels = lu_n, round(lu_mean[, -1], 3))
lu_table$Range <- round(apply(lu_mean[, -1], 1, function(x) max(x) - min(x)), 3)
knitr::kable(lu_table, caption = "Mean NDVI by land use; Range = highest minus lowest date")
```

| Class                 |  Pixels | February |   May | August | November | Range |
|:----------------------|--------:|---------:|------:|-------:|---------:|------:|
| Artificial            | 2545346 |    0.388 | 0.430 |  0.413 |    0.405 | 0.042 |
| Agricultural          | 5673208 |    0.510 | 0.632 |  0.425 |    0.397 | 0.235 |
| Forest / semi-natural | 2048469 |    0.522 | 0.831 |  0.772 |    0.638 | 0.310 |
| Wetland               |   49063 |    0.288 | 0.571 |  0.576 |    0.430 | 0.288 |
| Water-related         |  246223 |    0.393 | 0.604 |  0.617 |    0.521 | 0.223 |

Mean NDVI by land use; Range = highest minus lowest date

``` r
lu_long <- data.frame(
  Class = factor(rep(classes, 4), levels = classes),
  Month = factor(rep(months, each = 5), levels = months),
  Mean  = unlist(lu_mean[, -1]),
  SD    = unlist(lu_sd[, -1])
)

ggplot(lu_long, aes(Month, Mean, group = Class, colour = Class)) +
  geom_line(linewidth = 1) +
  geom_pointrange(aes(ymin = Mean - SD, ymax = Mean + SD)) +
  facet_wrap(~Class, nrow = 1) +
  scale_colour_manual(values = class_colours, guide = "none") +
  labs(x = NULL, y = "NDVI (mean and standard deviation)") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
```

<img src="Bologna_vegetation_files/figure-gfm/landuse-plot-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:**

- **Forest and semi-natural areas** had the highest mean on every date.
- **Agricultural areas** lost the most between May and August (-0.21).
  This fits the harvest of winter crops, but the land-use map does not
  say which crop grew in each field, so the cause is not tested here.
- **Artificial surfaces** changed least (range 0.042).

## 4.2 How much does land use explain?

With more than ten million pixels every difference would be
“significant”, and neighbouring pixels are not independent. A p-value
would say nothing useful. Instead, eta squared gives the share of NDVI
variance that lies *between* the five classes.

``` r
# Share of NDVI variance that lies between the classes of a map
eta_squared <- function(zones) {
  m <- zonal(ndvi, zones, fun = "mean", na.rm = TRUE)[, -1]
  n <- zonal(ndvi[[1]] * 0 + 1, zones, fun = "sum", na.rm = TRUE)[, 2]
  sapply(months, function(d) {
    grand   <- sum(m[[d]] * n, na.rm = TRUE) / sum(n, na.rm = TRUE)
    between <- sum(n * (m[[d]] - grand)^2, na.rm = TRUE)
    total   <- (sum(n, na.rm = TRUE) - 1) * ndvi_stats[d, "sd"]^2
    100 * between / total
  })
}
eta2 <- eta_squared(landuse)
```

Five classes may be too broad: “agricultural” puts vineyards, orchards
and cereal fields together. The same calculation is therefore repeated
with the detailed classes of the regional map.

``` r
polygons <- project(vect("data/processed/landuse_pilot.gpkg"), crs(ndvi))
polygons$code <- as.integer(as.character(polygons$COD_TOT))
detailed <- rasterize(polygons, ndvi[[1]], field = "code")

n_detailed    <- length(unique(polygons$code))
eta2_detailed <- eta_squared(detailed)
```

``` r
eta_plot <- data.frame(
  Month     = factor(rep(months, 2), levels = months),
  Map       = factor(rep(c("5 broad classes", paste(n_detailed, "detailed classes")), each = 4),
                     levels = c("5 broad classes", paste(n_detailed, "detailed classes"))),
  Explained = c(eta2, eta2_detailed)
)

ggplot(eta_plot, aes(Month, Explained, fill = Map)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = paste0(round(Explained), "%")),
            position = position_dodge(width = 0.9), vjust = -0.4) +
  scale_fill_manual(values = c("#9ecae1", "#08519c")) +
  scale_y_continuous(limits = c(0, 100)) +
  labs(x = NULL, y = "NDVI variance explained (%)", fill = NULL) +
  theme_minimal(base_size = 13) +
  theme(legend.position = "top")
```

<img src="Bologna_vegetation_files/figure-gfm/eta-plot-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** the five broad classes explain at most **26%** of
the variance (May) and only 6% in February. With 72 detailed classes the
maximum rises to **41%** (May), and in February and November the
explained share more than doubles. The broad classes were therefore too
coarse: “artificial” puts parks and industrial areas together, and
“agricultural” puts vineyards and arable land together. Even so, 59% or
more of the variation remains *inside* the detailed classes on every
date.

## 4.3 The seasonal calendar of the main land uses

``` r
main_uses <- c("3112" = "Oak and hornbeam woods", "3231" = "Shrubs and young trees",
               "2310" = "Meadows",                "2220" = "Orchards",
               "2210" = "Vineyards",              "2121" = "Irrigated arable land",
               "2110" = "Non-irrigated arable land", "3331" = "Badlands (calanchi)",
               "1411" = "Parks",                  "1121" = "Urban housing",
               "1211" = "Industrial areas",       "1222" = "Roads")

calendar <- zonal(ndvi, detailed, fun = "mean", na.rm = TRUE)
calendar <- calendar[calendar[, 1] %in% names(main_uses), ]
use      <- main_uses[as.character(calendar[, 1])]
use      <- factor(use, levels = use[order(rowMeans(calendar[, -1]))])

heat <- data.frame(
  Use   = rep(use, 4),
  Month = factor(rep(months, each = nrow(calendar)), levels = months),
  NDVI  = unlist(calendar[, -1])
)

ggplot(heat, aes(Month, Use, fill = NDVI)) +
  geom_tile(colour = "white", linewidth = 1) +
  geom_text(aes(label = sprintf("%.2f", NDVI), colour = NDVI > 0.55), show.legend = FALSE) +
  scale_colour_manual(values = c("white", "black")) +
  scale_fill_viridis(limits = c(0, 1)) +
  scale_x_discrete(position = "top") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank())
```

<img src="Bologna_vegetation_files/figure-gfm/heatmap-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** each row is a land use, from the greenest at the top
to the least green at the bottom.

- **Woods** have the strongest spring growth, from 0.55 in February to
  0.89 in May.
- **Farmland is not one thing.** Irrigated arable land falls from 0.64
  in May to 0.39 in August, while vineyards rise slightly and are
  greenest in August.
- **Meadows and non-irrigated arable land** dip in August and are
  greener again in November.
- **Roads and industrial areas** hardly change. Urban housing is much
  greener than both, which suggests that its pixels include gardens and
  trees.

# 5 Spatial patterns

> **In this part:** where greenness varies over short distances, and how
> four maps become two.

## 5.1 Local variability

The standard deviation in a moving window shows where greenness changes
over short distances. Spectral heterogeneity of this kind has been used
as a proxy of species diversity (Rocchini et al., 2010); here it is only
a measure of landscape texture, because I did not compare it with species data.

``` r
sd3 <- focal(ndvi$May, w = 3, fun = "sd")   # 30 m window
sd7 <- focal(ndvi$May, w = 7, fun = "sd")   # 70 m window
local_sd <- c(sd3, sd7)
names(local_sd) <- c("3 x 3 window", "7 x 7 window")
plot(local_sd, range = c(0, 0.4), fill_range = TRUE, col = inferno(100))
```

<img src="Bologna_vegetation_files/figure-gfm/local-sd-1.png" alt="" style="display: block; margin: auto;" />

``` r
sd_means <- global(local_sd, "mean", na.rm = TRUE)$mean
```

**Interpretation:** mean local variability rises from 0.066 to 0.106
with the larger window, because a larger window crosses more field, road
and river edges. The result depends on the scale chosen.

## 5.2 Multivariate analysis: PCA

The four dates are correlated. Principal component analysis (Jolliffe &
Cadima, 2016) summarises them in fewer, uncorrelated axes. The variables
are not standardised because all four are NDVI, in the same unit.

``` r
# s is the sample of 100,000 pixels taken in part 3

pca <- prcomp(s, center = TRUE, scale. = FALSE)

# The sign of a component is arbitrary: fix it so that August is positive
for (i in 1:2) if (pca$rotation["August", i] < 0) {
  pca$rotation[, i] <- -pca$rotation[, i]
  pca$x[, i]        <- -pca$x[, i]
}

explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
knitr::kable(rbind(round(pca$rotation, 2), `Variance (%)` = round(explained, 1)),
             caption = "PCA loadings and explained variance")
```

|              |   PC1 |   PC2 |   PC3 |   PC4 |
|--------------|------:|------:|------:|------:|
| February     |  0.37 | -0.70 | -0.48 |  0.38 |
| May          |  0.52 | -0.36 |  0.74 | -0.24 |
| August       |  0.57 |  0.57 |  0.07 |  0.59 |
| November     |  0.52 |  0.23 | -0.47 | -0.67 |
| Variance (%) | 60.70 | 21.30 | 11.70 |  6.30 |

PCA loadings and explained variance

**Interpretation:**

- **PC1 (61%)**: all loadings have the same sign, so it is overall
  greenness.
- **PC2 (21%)**: it separates pixels greener in August and November
  (high) from pixels greener in February and May (low).

``` r
pc <- predict(ndvi, pca)[[1:2]]
names(pc) <- c("PC1: overall greenness", "PC2: late minus early greenness")
im.multiframe(1, 2)
plot(pc[[1]], main = names(pc)[1], col = viridis(100))
plot(pc[[2]], main = names(pc)[2], range = c(-0.8, 0.8), fill_range = TRUE,
     col = hcl.colors(100, "Blue-Red", rev = TRUE))
```

<img src="Bologna_vegetation_files/figure-gfm/pca-maps-1.png" alt="" style="display: block; margin: auto;" />

## 5.3 Bivariate map

Each component is cut into three classes with the same number of pixels,
and the two are combined into nine colours.

``` r
third <- function(r) {
  q <- quantile(values(r, mat = FALSE), c(1/3, 2/3), na.rm = TRUE)
  classify(r, rbind(c(-Inf, q[1], 1), c(q[1], q[2], 2), c(q[2], Inf, 3)))
}
biv <- (third(pc[[1]]) - 1) * 3 + third(pc[[2]])

biv_colours <- c("#e8e8e8", "#ace4e4", "#5ac8c8",
                 "#dfb0d6", "#a5add3", "#5698b9",
                 "#be64ac", "#8c62aa", "#3b4994")

layout(matrix(1:2, 1), widths = c(3, 1))
plot(biv, type = "classes", col = biv_colours, legend = FALSE, main = "PC1 and PC2")
par(mar = c(14, 4, 14, 1))
image(1:3, 1:3, matrix(1:9, 3, byrow = TRUE), col = biv_colours, axes = FALSE,
      xlab = "PC1: greener", ylab = "PC2: greener late", asp = 1)
axis(1, 1:3, c("low", "mid", "high"), tick = FALSE)
axis(2, 1:3, c("low", "mid", "high"), tick = FALSE)
```

<img src="Bologna_vegetation_files/figure-gfm/bivariate-1.png" alt="" style="display: block; margin: auto;" />

**Interpretation:** the wooded hills are mostly in the high PC1 classes
and the city in the low ones.

“Low”, “mid” and “high” are relative to this study area. The city falls
in the high PC2 class mainly because its greenness hardly changes and
the middle of the PC2 scale is close to zero. It does not mean that the
city becomes much greener in autumn.

# 6 A species: where is a wild flower recorded?

> **In this part:** real plant observations are added to the landscape.

The previous sections describe the landscape. This one adds a species:
the broad-leaved anemone (*Anemone hortensis*), a wild flower that
blooms in late winter and spring. The observations come from GBIF, a
free database, and were made between February and April, 2018 to 2022.

People do not look for plants everywhere, so the map of a species also
shows where people walk. To reduce this problem, the anemone is compared
with **all plants** recorded in the same months, and not only with
random places.

``` r
library(spatstat)   # point pattern analysis

plants <- read.csv("data/plants_gbif.csv")                  # made by scripts/13_species_data.R
plants$anemone <- plants$species %in% "Anemone hortensis"

# Keep one record per species and place
plants <- plants[!duplicated(plants[, c("species", "decimalLongitude", "decimalLatitude")]), ]

points <- vect(plants, geom = c("decimalLongitude", "decimalLatitude"), crs = "EPSG:4326")
points <- crop(project(points, crs(ndvi)), study_area)

anemone <- points[points$anemone]
others  <- points[!points$anemone]
```

There are **314** different anemone points and 3485 points of other
plants.

## 6.1 Density map

``` r
e  <- as.vector(ext(study_area))
xy <- crds(anemone)
pattern <- ppp(xy[, 1], xy[, 2], window = owin(e[1:2], e[3:4]))

# Smoothing width (sigma) = 1000 m; * 1e6 changes points per square metre to square km
density_map <- density(pattern, sigma = 1000) * 1e6

# Turn the result into a raster, to plot it like the other maps
density_map <- rast(as.data.frame(density_map), type = "xyz", crs = crs(ndvi))
density_map <- mask(density_map, study_area)

im.multiframe(1, 2)
plot(landuse, type = "classes", col = adjustcolor(class_colours, 0.5), legend = FALSE,
     axes = FALSE, mar = c(1, 1, 3, 5), main = "Anemone points on land use")
points(anemone, pch = 21, bg = "black", col = "white", cex = 0.9)
plot(density_map, col = magma(100), axes = FALSE, mar = c(1, 1, 3, 5),
     main = "Anemone points per square km")
```

<img src="Bologna_vegetation_files/figure-gfm/species-density-1.png" alt="" style="display: block; margin: auto;" />

``` r
# Share of points in the southern half of the study area
middle <- mean(e[3:4])
south  <- function(p) round(100 * mean(crds(p)[, 2] < middle))
```

**Interpretation:** the anemone is recorded almost only in the south:
**99%** of its points are in the southern half of the study area,
against 77% of the other plants. People record more plants in the south
in general, but this explains only part of the pattern. The points
concentrate where the city meets the hills, and the plain is almost
empty.

## 6.2 Is it recorded in greener places?

Each point can be up to 100 m from its true position, so NDVI is
averaged in a circle of 100 m around it. February is used because it is
the image closest to the flowering season.

``` r
set.seed(123)
random <- spatSample(ndvi$February, 2000, method = "random", na.rm = TRUE, as.points = TRUE)

ndvi_around <- function(p) {
  extract(ndvi$February, buffer(p, 100), fun = "mean", na.rm = TRUE)[, 2]
}
greenness <- list("Random places" = ndvi_around(random),
                  "All other plants" = ndvi_around(others),
                  "Anemone" = ndvi_around(anemone))

green <- data.frame(NDVI  = unlist(greenness),
                    Group = factor(rep(names(greenness), lengths(greenness)),
                                   levels = names(greenness)))

ggplot(green, aes(NDVI, Group, fill = Group)) +
  geom_violin(colour = NA, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  scale_fill_manual(values = c("grey60", "#009E73", "#CC79A7"), guide = "none") +
  labs(x = "NDVI in February, 100 m around each point", y = NULL) +
  theme_minimal(base_size = 13)
```

<img src="Bologna_vegetation_files/figure-gfm/species-ndvi-1.png" alt="" style="display: block; margin: auto;" />

``` r
medians <- sapply(greenness, median, na.rm = TRUE)
```

``` r
share <- function(p) {
  class <- factor(extract(landuse, p)[, 2], levels = 1:5)
  round(100 * prop.table(table(class)), 1)
}
lu_share <- data.frame(Class = classes,
                       Study_area = round(100 * lu_n / sum(lu_n), 1),
                       Other_plants = as.vector(share(others)),
                       Anemone = as.vector(share(anemone)))
knitr::kable(lu_share, col.names = c("Class", "Study area", "Other plants", "Anemone"),
             caption = "Where the points are, in % of each group")
```

| Class                 | Study area | Other plants | Anemone |
|:----------------------|-----------:|-------------:|--------:|
| Artificial            |       24.1 |         60.1 |    41.4 |
| Agricultural          |       53.7 |         15.3 |    29.0 |
| Forest / semi-natural |       19.4 |         21.0 |    28.3 |
| Wetland               |        0.5 |          0.0 |     0.0 |
| Water-related         |        2.3 |          3.6 |     1.3 |

Where the points are, in % of each group

**Interpretation:**

- **Greenness:** the median NDVI around the anemone is 0.53, against
  0.50 for other plants and 0.49 for random places. The difference is
  small. The clearer result is that the anemone avoids the extremes: it
  is rarely recorded in places with very low or very high NDVI.
- **Land use:** compared with other plants, the anemone is recorded less
  in artificial areas (41% against 60%) and more in agricultural and
  forest areas. “Artificial” also includes parks and gardens.
- **What NDVI does not show:** hills and plain can be equally green, but
  the flower is found almost only in the hills. Greenness alone does not
  explain where a species lives.

# 7 Conclusions

1.  Forest and semi-natural areas were the greenest class on all four
    dates; artificial surfaces were the most stable.
2.  Agricultural areas had the largest drop from May to August. The drop
    is concentrated in arable land; vineyards did not lose greenness.
3.  Five broad land-use classes explain at most 26% of the NDVI
    variance, and 72 detailed classes at most 41%. A more detailed map
    helps, but more than half of the variation is still inside the
    classes.
4.  Two axes, overall greenness and early against late greenness, hold
    82% of the variation between the four dates.
5.  The broad-leaved anemone is recorded almost only in the southern
    hills, more clearly than other plants. Its places are only slightly
    greener than the others, so greenness alone does not explain where
    it is found.

## 7.1 Limitations

- Four dates in one year cannot show a trend or the exact timing of the
  season.
- NDVI is not biomass or biodiversity, and it saturates in dense
  vegetation.
- The cloud mask is automatic and keeps SCL classes 2 (dark areas) and 7
  (unclassified), so some shadow or thin cloud may remain. Low sun in
  February and November increases shadow on north-facing slopes.
- Pixels with zero or negative reflectance are removed. This can affect
  dark surfaces such as water: valid pixels cover about 96% of the
  wetland class and 98% of the water-related class, against more than
  99% of the other three.
- 10 m pixels on class borders mix two land uses.
- There were no field data to validate the maps.
- The plant observations show where people recorded a species, not
  everywhere it grows. Many names were given automatically by a plant
  app, so some may be wrong.
- The plants were recorded from 2018 to 2022, but the land use and NDVI
  are from 2020.

# 8 Data and reproducibility

## 8.1 Reproducibility check

The values below compare this run with the results saved on 17 December
2026.

``` r
check <- data.frame(
  Result   = c(paste("Mean NDVI", months), "Valid pixels", "PC1 (%)", "PC2 (%)",
               "Max. variance explained by land use (%)"),
  Saved    = c(0.4788, 0.6209, 0.4947, 0.4488, 10562309, 60.74, 21.29, 26.19),
  This_run = c(ndvi_stats$mean, valid_cells, explained[1:2], max(eta2))
)
check$Same  <- ifelse(abs(check$This_run / check$Saved - 1) < 0.01, "yes", "NO - check")
check[, 2:3] <- lapply(check[, 2:3], function(x) format(round(x, 4), scientific = FALSE,
                                                        drop0trailing = TRUE, trim = TRUE))
knitr::kable(check, align = "lrrl")
```

| Result                                  |    Saved | This_run | Same |
|:----------------------------------------|---------:|---------:|:-----|
| Mean NDVI February                      |   0.4788 |   0.4788 | yes  |
| Mean NDVI May                           |   0.6209 |   0.6209 | yes  |
| Mean NDVI August                        |   0.4947 |   0.4947 | yes  |
| Mean NDVI November                      |   0.4488 |   0.4488 | yes  |
| Valid pixels                            | 10562309 | 10562309 | yes  |
| PC1 (%)                                 |    60.74 |  60.7417 | yes  |
| PC2 (%)                                 |    21.29 |  21.2883 | yes  |
| Max. variance explained by land use (%) |    26.19 |  26.1944 | yes  |

## 8.2 Data availability

- **Sentinel-2:** Copernicus Data Space Ecosystem, Level-2A, processing
  baseline 05.00. Products:
  - `S2A_MSIL2A_20200228T101021_N0500_R022_T32TPQ_20230613T172424`
  - `S2B_MSIL2A_20200523T100559_N0500_R022_T32TPQ_20230509T002152`
  - `S2B_MSIL2A_20200821T100559_N0500_R022_T32TPQ_20230512T235511`
  - `S2B_MSIL2A_20201109T101239_N0500_R022_T32TPQ_20230404T061355`
- **Land use:** *Uso del suolo di dettaglio 2020*, Geoportale Regione
  Emilia-Romagna.
- **Plant observations:** GBIF.org, downloaded in December 2026 with
  `scripts/13_species_data.R`. Main datasets: <Pl@ntNet> automatically
  identified occurrences (<https://doi.org/10.15468/mma2ec>),
  iNaturalist Research-grade Observations
  (<https://doi.org/10.15468/ab3s5x>) and <Pl@ntNet> observations
  (<https://doi.org/10.15468/gtebaa>).
- **Code:** the `scripts/` folder rebuilds every file from these
  sources. The rasters are too large for GitHub.

# 9 References

- Drusch, M., et al. (2012). Sentinel-2: ESA’s optical high-resolution
  mission for GMES operational services. *Remote Sensing of
  Environment*, 120, 25–36. <https://doi.org/10.1016/j.rse.2011.11.026>
- Jolliffe, I. T., & Cadima, J. (2016). Principal component analysis: a
  review and recent developments. *Philosophical Transactions of the
  Royal Society A*, 374, 20150202.
  <https://doi.org/10.1098/rsta.2015.0202>
- Regione Emilia-Romagna. *Database uso del suolo di dettaglio 2020*,
  2023 edition. Geoportale Regione Emilia-Romagna.
- Rocchini, D. (2026). *R Coding for Ecology*. Springer.
  <https://doi.org/10.1007/978-3-031-99665-8>
- Rocchini, D., et al. (2010). Remotely sensed spectral heterogeneity as
  a proxy of species diversity: recent advances and open challenges.
  *Ecological Informatics*, 5(5), 318–329.
  <https://doi.org/10.1016/j.ecoinf.2010.06.001>
- Tucker, C. J. (1979). Red and photographic infrared linear
  combinations for monitoring vegetation. *Remote Sensing of
  Environment*, 8(2), 127–150.
  <https://doi.org/10.1016/0034-4257(79)90013-0>

This document contains modified Copernicus Sentinel data (2020).

``` r
sessionInfo()
```

    ## R version 4.6.2 (2026-10-29 ucrt)
    ## Platform: x86_64-w64-mingw32/x64
    ## Running under: Windows 11 x64 (build 26300)
    ## 
    ## Matrix products: default
    ##   LAPACK version 3.12.1
    ## 
    ## locale:
    ## [1] LC_COLLATE=English_United States.utf8 
    ## [2] LC_CTYPE=English_United States.utf8   
    ## [3] LC_MONETARY=English_United States.utf8
    ## [4] LC_NUMERIC=C                          
    ## [5] LC_TIME=English_United States.utf8    
    ## 
    ## time zone: Europe/Paris
    ## tzcode source: internal
    ## 
    ## attached base packages:
    ## [1] stats     graphics  grDevices utils     datasets  methods   base     
    ## 
    ## other attached packages:
    ##  [1] spatstat_3.6-3         spatstat.linnet_3.5-4  spatstat.model_3.7-2  
    ##  [4] rpart_4.1.27           spatstat.explore_3.8-3 nlme_3.1-171          
    ##  [7] spatstat.random_3.5-2  spatstat.geom_3.8-3    spatstat.univar_3.2-0 
    ## [10] spatstat.data_3.1-9    jsonlite_2.0.0         imageRy_0.2.0         
    ## [13] hexbin_1.28.6          viridis_0.6.5          viridisLite_0.4.3     
    ## [16] ggplot2_4.0.3          terra_1.9-60          
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] tidyselect_1.2.1      dplyr_1.2.1           farver_2.1.2         
    ##  [4] fields_18.0           S7_0.2.2              fastmap_1.2.0        
    ##  [7] gh_1.6.1              pandoc_0.2.0          digest_0.6.39        
    ## [10] dotCall64_1.2         lifecycle_1.0.5       ellipsis_0.3.3       
    ## [13] magrittr_2.0.5        compiler_4.6.2        rlang_1.3.0          
    ## [16] sass_0.4.10           tools_4.6.2           yaml_2.3.12          
    ## [19] knitr_1.52            labeling_0.4.3        pkgbuild_1.4.8       
    ## [22] curl_8.1.0            RColorBrewer_1.1-3    pkgload_1.5.3        
    ## [25] abind_1.4-8           withr_3.0.3           purrr_1.2.2          
    ## [28] grid_4.6.2            polyclip_1.10-7       gitcreds_0.1.2       
    ## [31] scales_1.4.0          ggridges_0.5.7        spatstat.utils_3.2-5 
    ## [34] dichromat_2.0-1       cli_3.6.6             rmarkdown_2.32       
    ## [37] generics_0.1.4        otel_0.2.0            sessioninfo_1.2.4    
    ## [40] cachem_1.1.0          splines_4.6.2         maps_3.4.3           
    ## [43] vctrs_0.7.3           devtools_2.5.2        Matrix_1.7-6         
    ## [46] tensor_1.5.1          jquerylib_0.1.4       goftest_1.2-3        
    ## [49] glue_1.8.1            spam_2.11-4           codetools_0.2-20     
    ## [52] gtable_0.3.6          deldir_2.0-4          tibble_3.3.1         
    ## [55] pillar_1.11.1         rappdirs_0.3.4        htmltools_0.5.9      
    ## [58] R6_2.6.1              httr2_1.3.0           evaluate_1.0.5       
    ## [61] lattice_0.23-1        memoise_2.0.1         bslib_0.12.0         
    ## [64] Rcpp_1.1.2            gridExtra_2.3.1       spatstat.sparse_3.2-0
    ## [67] mgcv_1.9-4            xfun_0.61             fs_2.1.0             
    ## [70] usethis_3.2.2         pkgconfig_2.0.3
