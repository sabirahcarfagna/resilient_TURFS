# EQUATORWARD RANGE POSITION AND HABITAT SUITABILITY CHANGE --------------------

library(terra)
library(sf)
library(dplyr)
library(readr)
library(fixest)
library(modelsummary)

# LOAD DATA -------------------------------------------------------------------

#SDM rasters needed to know wherfe each spp currently has SH
raster_dir <- "data/processed/sdm_rasters"

#Species specific cutoff to know which cells count as suitable
cutoffs <- read_csv("data/processed/sdm_cutoffs.csv", show_col_types = FALSE)

turf_metrics <- read_csv(
  "data/processed/turf_metrics/turf_species_metrics_exact.csv",
  show_col_types = FALSE
)

# EQUATORWARD REFERENCE LATITUDE FOR EACH SPECIES ------------------------------

#function to identify latitude of equatorward end of each species' suitable habitat

# go through every AphiaID in the cutoff CSV
# for each species, use its AphiaID to find its current SDM and its corresponding cutoff.
species_edges <- lapply(cutoffs$aphia_id, function(aphia) {
  
  #find the cutoff associated with this ID in the cutoff CSV
  threshold <- cutoffs$cutoff[cutoffs$aphia_id == aphia]
  
  #find and open the current SDM file for this ID ("aphiaID_current.tif")
  r <- rast(file.path(raster_dir, paste0(aphia, "_current.tif")))
  
  #compare each cell's HSI to the species-specific cutoff
  #create a raster where T/F is suitable/unsuitable.
  suitable <- r > threshold
  
  #convert suitability raster into table containing each cell's
  #long, lat, and suitability status
  #remove cells with NA values
  #keep only TRUE cells (suitable)
  cells <- as.data.frame(suitable, xy = TRUE, na.rm = TRUE) |>
    filter(current == TRUE)
  
  #if table has no suitable cells (like purple sea urchin)
  #return a row with ID and NA
  if (nrow(cells) == 0) {
    return(data.frame(aphia_id = aphia, edge_latitude = NA_real_,
                      crosses_equator = NA))
  }
  
  #find southernmost and northernmost latitudes where specie has suitable habitat
  min_lat <- min(cells$y)
  max_lat <- max(cells$y)
  
  #if min latitude is negative and max is positive
  #the specie crosses  the equator, so "crosses" is TRUE
  crosses <- min_lat < 0 && max_lat > 0
  
  #detemrine which lat to use as the species equatorward edge
  
  #if specie crosses the equator, use 0 deg (equator)
  if (crosses) {
    edge <- 0
    
    #otherwise use 5th percentile of suitable latitudes
  } else if (min_lat >= 0) {
    edge <- quantile(cells$y, 0.05)
  } else {
    edge <- NA_real_
  }
  
  #create table with one row for current specie
  #save aphiaID, reference latitude, and whether suitable habitat crosses equator
  data.frame(aphia_id = aphia, edge_latitude = as.numeric(edge),
             crosses_equator = crosses)
  
  #finish loop through all AphiaIDs and combine in one table
  #called species_edges
})
species_edges <- bind_rows(species_edges)

# TURF COORDINATES ------------------------------------------------------------

#open geopkg with mex turf boundaries
turfs <- st_read("data/turfs/mex_turfs_combined.gpkg")

#create table containing one location for each turf
turf_coords <- turfs |>
  #keep only subid and geom
  select(sub_id) |>
  #project into ESPG6933
  st_transform(6933) |>
  #group rows belonging to the same sub-ID
  group_by(sub_id) |>
  summarise() |>
  #find center of turf
  st_centroid() |>
  #convert the coords back to long and lat
  st_transform(4326)

coordinates <- st_coordinates(turf_coords)
turf_coords$longitude <- coordinates[, 1]
turf_coords$latitude <- coordinates[, 2]

#remove geometry, leaving just sub-ID and coordinates
turf_coords <- st_drop_geometry(turf_coords)

# DISTANCE FROM EQUATORWARD REFERENCE -----------------------------------------

# keep the TURF-species pairs under current conditions
distances <- turf_metrics |>
  filter(scenario == "current") |>
  select(sub_id, aphia_id) |>
  #add each TURF's centroid latitude and longitude
  left_join(select(turf_coords, sub_id, latitude, longitude),
            by = "sub_id") |>
  #add each species equatorward reference latitude
  left_join(species_edges, by = "aphia_id") |>
  #calculate geographic distance between the TURF centroid
  #and the species' reference latitude along the same longitude
  #convert distance from meters to kilometers
  # +ive values mean TURF is farther north than the reference
  # -ive values mean its farther south
  rowwise() |>
  mutate(
    distance_km = sign(latitude - edge_latitude) *
      as.numeric(st_distance(
        st_sfc(st_point(c(longitude, latitude)), crs = 4326),
        st_sfc(st_point(c(longitude, edge_latitude)), crs = 4326)
      )) / 1000
  ) |>
  ungroup()

# CHANGE IN MEAN HSI AND PERCENT SUITABLE --------------------------------------

# create temporary table containing current mean HSI for each
# TURF-species pair. Rename mean_hsi to current_hsi so we can distinguish
# the starting HSI from the future HSI when calculating changes.
baseline <- turf_metrics |>
  filter(scenario == "current") |>
  select(sub_id, aphia_id, current_hsi = mean_hsi,
         current_percent = percent_suitable)
#create dataset containing future observations and their HSI changes
#start by keeping only future scenarios from turf_metrics.
regression_data <- turf_metrics |>
  filter(scenario != "current") |>
  # add current HSI from baseline to each future observation,
  # matching observations belonging to the same TURF and species.
  # so I can compare future HSI with the starting HSI.
  left_join(baseline, by = c("sub_id", "aphia_id")) |>
  left_join(select(distances, sub_id, aphia_id, distance_km),
            by = c("sub_id", "aphia_id")) |>
  # Change in mean HSI (future minus current)
  # Distance expressed per 100 km
  mutate(change_hsi = mean_hsi - current_hsi,
         distance_100km = distance_km / 100,
         change_percent = percent_suitable - current_percent)

# PREPARE REGRESSION DATA ------------------------------------------------------

#create final dataset
#start with regression_data (contains future HSI changes and distance from reference latitude)
regression_data <- regression_data |>
  #add long and lat of each TURF centroid
  #towe need these for Conley SEs
  left_join(turf_coords, by = "sub_id") |>
  #remove missing values
  filter(!is.na(change_hsi), !is.na(distance_100km),
         !is.na(latitude), !is.na(longitude)) |>
  #extract everything after the underscore in the scenario name
  #rcp85_2100 becomes "2100"
  #set 2050 as reference period for regression
  mutate(period = factor(sub(".*_", "", scenario), levels = c("2050", "2100")),
         #rcp85_2100 becomes "rcp85"
         #set rcp26 as reference emission scenario
         rcp = factor(sub("_.*", "", scenario), levels = c("rcp26", "rcp45", "rcp85")))

# REGRESSIONS: SPECIES + RCP + PERIOD ------------------------------------------

# Species fixed effects
# Conley spatial standard errors with a 100 km cutoff.
hsi_model <- feols(
  change_hsi ~ distance_100km + rcp + period | aphia_id,
  data = regression_data,
  vcov = conley(100) ~ latitude + longitude
)

percent_model <- feols(
  change_percent ~ distance_100km + rcp + period | aphia_id,
  data = regression_data,
  vcov = conley(100) ~ latitude + longitude
)

# SPECIES RICHNESS ------------------------------------------------------------
# Richness is measured per TURF not per species. Use TURF latitude instead
# of species distance, with RCP and period as controls.

richness_metrics <- read_csv(
  "data/processed/turf_metrics/turf_species_richness_exact.csv",
  show_col_types = FALSE
)

richness_baseline <- richness_metrics |>
  filter(scenario == "current") |>
  select(sub_id, current_richness = species_richness)

richness_data <- richness_metrics |>
  filter(scenario != "current") |>
  left_join(richness_baseline, by = "sub_id") |>
  left_join(turf_coords, by = "sub_id") |>
  rowwise() |>
  mutate(
    change_richness = species_richness - current_richness,
    latitude_100km = sign(latitude) *
      as.numeric(st_distance(
        st_sfc(st_point(c(longitude, latitude)), crs = 4326),
        st_sfc(st_point(c(longitude, 0)), crs = 4326)
      )) / 100000,
    period = factor(sub(".*_", "", scenario), levels = c("2050", "2100")),
    rcp = factor(sub("_.*", "", scenario), levels = c("rcp26", "rcp45", "rcp85"))
  ) |>
  ungroup() |>
  filter(!is.na(change_richness), !is.na(latitude_100km), !is.na(longitude))

richness_model <- feols(
  change_richness ~ latitude_100km + rcp + period,
  data = richness_data,
  vcov = conley(100) ~ latitude + longitude
)

# RESULTS TABLE ---------------------------------------------------------------

hsi_results <- broom::tidy(hsi_model, conf.int = TRUE) |>
  filter(term == "distance_100km") |>
  mutate(Metric = "Mean HSI", N = nobs(hsi_model))

percent_results <- broom::tidy(percent_model, conf.int = TRUE) |>
  filter(term == "distance_100km") |>
  mutate(Metric = "Suitable habitat (%)", N = nobs(percent_model))

richness_results <- broom::tidy(richness_model, conf.int = TRUE) |>
  filter(term == "latitude_100km") |>
  mutate(Metric = "Species richness", N = nobs(richness_model))

results <- bind_rows(hsi_results, percent_results, richness_results) |>
  select(Metric, estimate, std.error, conf.low, conf.high, p.value, N)

print(results)

# EXPORT REGRESSION TABLE TO LATEX --------------------------------------------

dir.create("outputs/thesis_figures", recursive = TRUE, showWarnings = FALSE)

results_table <- results
names(results_table) <- c("Metric", "Estimate", "Std. Error", "CI Lower",
                          "CI Upper", "p-value", "N")

datasummary_df(results_table, fmt = 4,
               output = "outputs/thesis_figures/h3_regression.tex",
               title = NULL)

