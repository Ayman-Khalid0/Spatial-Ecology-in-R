# ============================================================
# Script: 13_species_data.R
# Purpose: Download plant observations around Bologna from GBIF
#          (February-April, 2018-2022, located to within 100 m)
# ============================================================

library(jsonlite)

if (!dir.exists("data")) stop("Set the working directory to the project folder.")

url <- paste0("https://api.gbif.org/v1/occurrence/search?taxonKey=6",   # 6 = plants
              "&decimalLongitude=11.15,11.55&decimalLatitude=44.35,44.65",
              "&year=2018,2022&month=2,4&coordinateUncertaintyInMeters=0,100",
              "&hasCoordinate=true&hasGeospatialIssue=false",
              "&occurrenceStatus=PRESENT&limit=300&offset=")

columns <- c("key", "species", "decimalLongitude", "decimalLatitude",
             "coordinateUncertaintyInMeters", "year", "month", "datasetKey")

# GBIF gives 300 records at a time: repeat until the last page
pages  <- list()
offset <- 0
repeat {
  page <- fromJSON(paste0(url, format(offset, scientific = FALSE)))
  pages[[length(pages) + 1]] <- page$results[, columns]
  cat("Downloaded", offset + nrow(page$results), "of", page$count, "\n")
  if (page$endOfRecords) break
  offset <- offset + 300
}
plants <- do.call(rbind, pages)
plants <- plants[!duplicated(plants$key), ]

write.csv(plants, "data/plants_gbif.csv", row.names = FALSE)
cat("Saved: data/plants_gbif.csv |", nrow(plants), "plants, of which",
    sum(plants$species == "Anemone hortensis", na.rm = TRUE), "anemones\n")
