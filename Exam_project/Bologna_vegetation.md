Vegetation greenness and land use around Bologna in 2020
================
Ayman Said
2026-12-27

- [Question](#question)
- [Study area and data](#study-area-and-data)
- [The satellite image](#the-satellite-image)
- [From satellite image to NDVI](#from-satellite-image-to-ndvi)
- [Greenness on four dates](#greenness-on-four-dates)
  - [Distribution of values](#distribution-of-values)
- [Change between dates](#change-between-dates)
- [Greenness by land use](#greenness-by-land-use)
  - [How much does land use explain?](#how-much-does-land-use-explain)
  - [The seasonal calendar of the main land
    uses](#the-seasonal-calendar-of-the-main-land-uses)
- [Local variability](#local-variability)
- [Multivariate analysis: PCA](#multivariate-analysis-pca)
  - [Bivariate map](#bivariate-map)
- [August against November](#august-against-november)
- [Conclusions](#conclusions)
- [Limitations](#limitations)
- [Reproducibility check](#reproducibility-check)
- [Data availability](#data-availability)
- [References](#references)

# Question

**How did vegetation greenness differ between land-use types on four
dates in 2020 around Bologna, and how much of the greenness pattern does
land use explain?**

Greenness is measured with the Normalised Difference Vegetation Index
(NDVI; Tucker, 1979), which compares the near infrared light reflected
by leaves with the red light they absorb:

$$NDVI = \frac{NIR - Red}{NIR + Red}$$

The four images are four separate observations. They are not continuous
monitoring of the year.

``` r
library(terra)     # raster and vector data
library(ggplot2)   # graphs
library(viridis)   # colour-blind friendly palettes
library(hexbin)    # hexagon binning
library(imageRy)   # course package: ridgeline plots and multiframes

terraOptions(progress = 0)   # no progress bars in the report
```

# Study area and data

The study area is a rectangle of about 1061 km² that covers the city of
Bologna, the Po Plain to the north and the first Apennine hills to the
south.

| Data | Source | Use |
|----|----|----|
| Sentinel-2 Level-2A, tile T32TPQ, baseline 05.00 | Copernicus | Red (B04) and NIR (B08) at 10 m, scene classification (SCL) at 20 m |
| Detailed land use 2020 | Regione Emilia-Romagna | Five broad land-use classes |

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

# The satellite image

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

# From satellite image to NDVI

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

# Greenness on four dates

``` r
plot(ndvi, range = c(-0.2, 1), fill_range = TRUE, col = viridis(100))
```

<img src="Bologna_vegetation_files/figure-gfm/ndvi-maps-1.png" alt="" style="display: block; margin: auto;" />

``` r
ndvi_stats <- global(ndvi, c("mean", "sd"), na.rm = TRUE)
knitr::kable(ndvi_stats, digits = 3, caption = "NDVI on each date, all valid pixels")
```

|          |  mean |    sd |
|:---------|------:|------:|
| February | 0.479 | 0.241 |
| May      | 0.621 | 0.258 |
| August   | 0.495 | 0.274 |
| November | 0.449 | 0.246 |

NDVI on each date, all valid pixels

**Interpretation:** mean NDVI was highest in May (0.62) and lowest in
November (0.45).

## Distribution of values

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

# Change between dates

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
|:------------------|-------:|------:|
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

# Greenness by land use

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

## How much does land use explain?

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

## The seasonal calendar of the main land uses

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

# Local variability

The standard deviation in a moving window shows where greenness changes
over short distances. Spectral heterogeneity of this kind has been used
as a proxy of species diversity (Rocchini et al., 2010); here it is only
a measure of landscape texture, because no species data were collected.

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

# Multivariate analysis: PCA

The four dates are correlated. Principal component analysis (Jolliffe &
Cadima, 2016) summarises them in fewer, uncorrelated axes. The variables
are not standardised because all four are NDVI, in the same unit.

``` r
set.seed(123)
s <- spatSample(ndvi, 100000, method = "random", na.rm = TRUE, as.df = TRUE)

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
|:-------------|------:|------:|------:|------:|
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

## Bivariate map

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

# August against November

``` r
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

# Conclusions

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

# Limitations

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
- There were no field data to validate the results.

# Reproducibility check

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

# Data availability

- **Sentinel-2:** Copernicus Data Space Ecosystem, Level-2A, processing
  baseline 05.00. Products:
  - `S2A_MSIL2A_20200228T101021_N0500_R022_T32TPQ_20230613T172424`
  - `S2B_MSIL2A_20200523T100559_N0500_R022_T32TPQ_20230509T002152`
  - `S2B_MSIL2A_20200821T100559_N0500_R022_T32TPQ_20230512T235511`
  - `S2B_MSIL2A_20201109T101239_N0500_R022_T32TPQ_20230404T061355`
- **Land use:** *Uso del suolo di dettaglio 2020*, Geoportale Regione
  Emilia-Romagna.
- **Code:** the `scripts/` folder rebuilds every file from these
  sources. The rasters are too large for GitHub.

# References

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
    ## [1] imageRy_0.2.0     hexbin_1.28.6     viridis_0.6.5     viridisLite_0.4.3
    ## [5] ggplot2_4.0.3     terra_1.9-60     
    ## 
    ## loaded via a namespace (and not attached):
    ##  [1] rappdirs_0.3.4     sass_0.4.10        generics_0.1.4     lattice_0.23-1    
    ##  [5] digest_0.6.39      magrittr_2.0.5     evaluate_1.0.5     grid_4.6.2        
    ##  [9] RColorBrewer_1.1-3 maps_3.4.3         pkgload_1.5.3      fastmap_1.2.0     
    ## [13] jsonlite_2.0.0     sessioninfo_1.2.4  pkgbuild_1.4.8     gridExtra_2.3.1   
    ## [17] spam_2.11-4        purrr_1.2.2        scales_1.4.0       codetools_0.2-20  
    ## [21] httr2_1.3.0        jquerylib_0.1.4    cli_3.6.6          rlang_1.3.0       
    ## [25] gitcreds_0.1.2     splines_4.6.2      ellipsis_0.3.3     withr_3.0.3       
    ## [29] cachem_1.1.0       yaml_2.3.12        devtools_2.5.2     otel_0.2.0        
    ## [33] tools_4.6.2        memoise_2.0.1      dplyr_1.2.1        pandoc_0.2.0      
    ## [37] curl_8.1.0         vctrs_0.7.3        R6_2.6.1           ggridges_0.5.7    
    ## [41] lifecycle_1.0.5    fs_2.1.0           usethis_3.2.2      pkgconfig_2.0.3   
    ## [45] pillar_1.11.1      bslib_0.12.0       gtable_0.3.6       glue_1.8.1        
    ## [49] gh_1.6.1           Rcpp_1.1.2         fields_18.0        xfun_0.61         
    ## [53] tibble_3.3.1       tidyselect_1.2.1   knitr_1.52         dichromat_2.0-1   
    ## [57] farver_2.1.2       htmltools_0.5.9    rmarkdown_2.32     labeling_0.4.3    
    ## [61] dotCall64_1.2      compiler_4.6.2     S7_0.2.2
