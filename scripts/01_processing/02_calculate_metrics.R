# CALCULATE METRICS------------------------------------------------------------
#
# This script calculates habitat suitability metrics for target species
# within Mexican TURFs
#
#1. identify the species and scenario from each raster filename
#    and find the TURFs that target that specie
#
#2. caluclate the following for each TURF x species x scenario:
#    - mean HSI of all valid cells
#    - percent of the TURF that is suitable
#    - species presence based on the threshold (which is now 0)
#
#3. process_raster_metrics() brings these functions together and calculates
#    the metrics for one species x scenario raster.
#
#4. all raster files are processed and combined into one species-level
#    metrics table.
#
# 5. Species richness is then calculated from the species-level results
#    producing one richness value for each TURF x scenario.
#
# outputs:
# - all_metrics_combined = TURF x species x scenario metrics
# - species_richness     = TURF x scenario species richness
# -----------------------------------------------------------------------------

# PACKAGES ---------------------------------------------------------------------

library(terra)
library(sf)
library(dplyr)
library(exactextractr)

# FILE PATHS -------------------------------------------------------------------

# folder containing processed SDM rasters
raster_folder <- "data/processed/sdm_rasters"

cutoff_file <- "data/processed/sdm_cutoffs.csv"

# file of cleaned ere TURFs and species 
turf_file <- "data/turfs/mex_turfs_combined.gpkg"

# directory where the calculated TURF metrics will be saved.
dir.create("data/processed/turf_metrics", recursive = TRUE, showWarnings = FALSE)

# LOAD TURF DATA ---------------------------------------------------------------

# Load  cleaned TURF polygons and species info
turfs <- st_read(turf_file)

# Exclude 4 estuarine Eastern Oyster TURFs in Ver
#with valid HSI but no valid future projections
turfs <- turfs |>
  filter(!sub_id %in% c("193_1", "203_1", "205_1", "209_1"))

# Load species-specific AquaX HSI cutoffs
species_cutoffs <- readr::read_csv(
  cutoff_file,
  show_col_types = FALSE
)

# LIST RASTERS -----------------------------------------------------------------

raster_files <- list.files(
  path = raster_folder,
  pattern = "\\.tif$",
  full.names = TRUE
)

# Exclude purple sea urchin due to incomplete future projections
raster_files <- raster_files[
  !grepl("^240747_", basename(raster_files))
]

# FUNCTION: get_raster_aphia_id -----------------------------------------------
# gets the aphia id from the raster file name

get_raster_aphia_id <- function(file) {
  sub("_.*", "", basename(file))
}

# FUNCTION: get_raster_scenario -----------------------------------------------
#gets the scenario 

get_raster_scenario <- function(file) {
  filename <- basename(file)
  filename <- tools::file_path_sans_ext(filename)
  scenario <- sub("^[0-9]+_", "", filename)
  return(scenario)
}

# FUNCTION: get_species_turfs -----------------------------------------------
#given an aphiaID, which turfs target that species

get_species_turfs <- function(target_aphia_id) {
  turfs |>
    filter(aphia_id == target_aphia_id)
}

# FUNCTION: get_modeled_turf_polygons --------------------------------------------
# Creates one unique polygon for each sub-ID that
# target at least one species for which we have SDM.
#
# Unlike get_species_turfs(), these are NOT filtered
# according to which species the TURF currently targets.
#
# These polygons are used to look at habitat suitability for all modeled
# species, including those not currently targeted by each TURF.

get_modeled_turf_polygons <- function() {
  # Aphia IDs for which we have AquaX rasters
  modeled_aphia_ids <- sapply(raster_files, get_raster_aphia_id)
  modeled_aphia_ids <- unique(modeled_aphia_ids)
  
  # find the sub IDs that have at least one target species 
  # for which we have an AquaX SDM. 
  modeled_sub_ids <- turfs |>
    st_drop_geometry() |>
    filter(as.character(aphia_id) %in% modeled_aphia_ids) |>
    distinct(sub_id) |>
    pull(sub_id)
  
  # Keep one spatial geometry per modeled sub-ID.
  #
  # A sub-ID can occur on multiple rows because it can target
  # multiple species, so we group and union its geom.
  modeled_turf_polygons <- turfs |>
    filter(sub_id %in% modeled_sub_ids) |>
    group_by(sub_id) |>
    summarise(
      turf_id = first(turf_id),
      .groups = "drop"
    )
  
  return(modeled_turf_polygons)
}

# FUNCTION: get_species_cutoff -----------------------------------------------

get_species_cutoff <- function(target_aphia_id) {
  species_cutoffs |>
    filter(as.character(aphia_id) == target_aphia_id) |>
    pull(cutoff)
}

# FUNCTION: load_matching_raster_data -----------------------------------------
#prepares everything needed for the calculations
#converts the coordinates 

#one function that takes a single raster file
#(one specie, one scenario)
load_matching_raster_data <- function(file) {
  aphia_id <- get_raster_aphia_id(file)
  
  cutoff <- get_species_cutoff(aphia_id)
  
  scenario <- get_raster_scenario(file)
  
  raster <- rast(file)
  
  species_turfs <- get_species_turfs(aphia_id)
  if (nrow(species_turfs) == 0) {
    return(NULL)
  }
  
  #transform CRS 
  species_turfs <- st_transform(species_turfs, crs = crs(raster))
  
  #for each TURF polygon, what are the HSI values
  # of every raster cell that falls inside it
  extracted_values <- exactextractr::exact_extract(
    raster, species_turfs, include_area = TRUE
  ) |>
    bind_rows(.id = "ID") |>
    mutate(
      ID = as.integer(ID),
      overlap_area = coverage_fraction * area
    )
  
  # Rename the raster value column to HSI
  extracted_values <- extracted_values |>
    rename(hsi = value)
  
  #starting to create a lookup table
  turf_lookup <- species_turfs |>
    st_drop_geometry() |>
    # Create temporary ID that matches the numbering
    # assigned to the exact_extract() results so extracted raster
    # values can be linked back to the correct TURFs.
    mutate(ID = row_number()) %>% 
    # Keep only the identifiers needed
    # for the metric calculations
    select(ID, sub_id, turf_id, aphia_id)
  # Add the corresponding TURF identifiers
  # to each extracted raster value
  extracted_values <- extracted_values |>
    left_join(turf_lookup, by = "ID")
  # Bundle all prepared data into a single object
  return(
    list(
      scenario = scenario,
      cutoff = cutoff,
      extracted_values = extracted_values
    )
  )
}

# FUNCTION: load_all_turf_raster_data -----------------------------------------
# Prepares one species x scenario raster for ALL modeled TURF areas,
# regardless of whether each TURF currently targets that species.
# This is to detect potential suitable habitat for species
# that are not currently targeted by a TURF.

load_all_turf_raster_data <- function(file) {
  aphia_id <- get_raster_aphia_id(file)
  
  cutoff <- get_species_cutoff(aphia_id)
  
  scenario <- get_raster_scenario(file)
  
  raster <- rast(file)
  
  # Use all modeled spatial sub-IDs rather than only
  # the TURFs that currently target this species
  all_turfs <- modeled_turf_polygons
  
  # Transform TURFs to match raster CRS
  all_turfs <- st_transform(all_turfs, crs = crs(raster))
  
  # Extract HSI values and the fraction of each raster cell
  # that overlaps each modeled TURF
  extracted_values <- exactextractr::exact_extract(
    raster, all_turfs, include_area = TRUE
  ) |>
    bind_rows(.id = "ID") |>
    mutate(
      ID = as.integer(ID),
      overlap_area = coverage_fraction * area
    )
  
  # Rename the raster value column to HSI
  extracted_values <- extracted_values |>
    rename(hsi = value)
  
  # Create lookup table connecting exact extraction IDs
  # back to the correct spatial sub-ID
  turf_lookup <- all_turfs |>
    st_drop_geometry() |>
    mutate(ID = row_number()) |>
    select(ID, sub_id, turf_id)
  
  extracted_values <- extracted_values |>
    left_join(turf_lookup, by = "ID") |>
    mutate(aphia_id = aphia_id)
  
  return(
    list(
      scenario = scenario,
      cutoff = cutoff,
      extracted_values = extracted_values
    )
  )
}

# FUNCTION: calculate_mean_hsi -----------------------------------------------

calculate_mean_hsi <- function(extracted_values) {
  extracted_values |>
    group_by(sub_id, turf_id, aphia_id) |>
    summarise(
      
      n_valid_cells = sum(!is.na(hsi)),
      
      mean_hsi = if (n_valid_cells == 0) {
        NA_real_
      } else {
        weighted.mean(hsi, overlap_area, na.rm = TRUE)
      },
      
      sd_hsi = if (n_valid_cells == 0) {
        NA_real_
      } else {
        sqrt(
          weighted.mean(
            (hsi - mean_hsi)^2,
            overlap_area,
            na.rm = TRUE
          )
        )
      },
      
      .groups = "drop"
    ) |>
    select(-n_valid_cells)
}

# FUNCTION: calculate_percent_suitable ---------------------------------------

calculate_percent_suitable <- function(extracted_values, cutoff) {
  extracted_values |>
    group_by(sub_id, turf_id, aphia_id) |>
    summarise(
      
      # Number of cells with an HSI
      n_valid_cells = sum(!is.na(hsi)),
      
      # Percent suitable habitat, weighted by the fraction
      # of each raster cell that overlaps the TURF
      percent_suitable = if (n_valid_cells == 0) {
        # No HSI is available
        NA_real_
      } else {
        # Calculate suitable covered area as a percentage
        # of the total covered area with valid HSI values
        100 * sum(overlap_area[hsi > cutoff], na.rm = TRUE) /
          sum(overlap_area[!is.na(hsi)], na.rm = TRUE)
      },
      
      .groups = "drop"
    ) |>
    select(-n_valid_cells)
}

# FUNCTION: calculate_species_richness ----------------------------------------
calculate_species_richness <- function(species_presence) {
  species_presence |>
    group_by(sub_id, aphia_id) |>
    filter(n_distinct(scenario) == 7, all(!is.na(percent_suitable))) |>
    ungroup() |>
    group_by(sub_id, turf_id, scenario) |>
    summarise(
      species_richness = sum(present),
      .groups = "drop"
    )
}

# FUNCTION: process_raster_metrics --------------------------------------------

# Process one species-scenario raster from start to finish 
# and calculate habitat suitability metrics 
# for all TURFs that target that species
process_raster_metrics <- function(file) {
  # Prepare the raster, matching TURFs, scenario,
  # and extracted HSI values for this file
  data <- load_matching_raster_data(file)
  
  if (is.null(data)) {
    return(NULL)
  }
  
  #calculate mean HSI
  mean_hsi <- calculate_mean_hsi(data$extracted_values)
  
  #caluclate percent of suitable habitat
  percent_suitable <- calculate_percent_suitable(data$extracted_values, data$cutoff)
  
  #combine the two metrics tables
  #using the TURF and species identifiers
  metrics <- mean_hsi |>
    left_join(percent_suitable, by = c("sub_id", "turf_id", "aphia_id"))
  
  # use percent suitable habitat to classify whether
  # the species is present in each TURF.
  metrics <- metrics |>
    mutate(present = percent_suitable > 0)
  
  #add scenario associated to this raster
  metrics <- metrics |>
    mutate(scenario = data$scenario)
  
  #return completed metric table 
  return(metrics)
}

# FUNCTION: process_all_turf_metrics ------------------------------------------
# Calculate percent suitable habitat and species presence
# for all modeled TURFs using the extracted raster values.
#
# This produces percent suitable habitat for every
# modeled TURF x modeled species x scenario combination.

process_all_turf_metrics <- function(file) {
  # Prepare this species raster for all modeled TURFs
  data <- load_all_turf_raster_data(file)
  
  # Calculate percent suitable habitat
  percent_suitable <- calculate_percent_suitable(data$extracted_values, data$cutoff)
  
  # Classify species as having suitable habitat
  # whenever percent suitable > 0
  metrics <- percent_suitable |>
    mutate(present = percent_suitable > 0)
  
  # Add scenario
  metrics <- metrics |>
    mutate(scenario = data$scenario)
  
  return(metrics)
}

# PROCESS ALL RASTERS ----------------------------------------------------------

all_metrics <- lapply(raster_files, process_raster_metrics)
# COMBINE ALL RASTER METRICS --------------------------------------------------

all_metrics_combined <- bind_rows(all_metrics)

# CALCULATE SPECIES RICHNESS --------------------------------------------------

species_richness <- calculate_species_richness(all_metrics_combined)

# CALCULATE POTENTIAL SPECIES REDISTRIBUTION ---------------------------------
#
# Evaluate every modeled AquaX species within every modeled TURF sub-ID,
# regardless of whether that species is currently targeted there.
#
# Number of observations depends on the modeled sub-IDs and species.

modeled_turf_polygons <- get_modeled_turf_polygons()

potential_metrics <- lapply(raster_files, process_all_turf_metrics)

potential_metrics_combined <- bind_rows(potential_metrics)

# SAVE OUTPUT TABLES ----------------------------------------------------------

# Save exact extraction metrics separately
# so we can compare them with the old results
readr::write_csv(
  all_metrics_combined,
  "data/processed/turf_metrics/turf_species_metrics_exact.csv"
)

# Save TURF-level species richness
readr::write_csv(
  species_richness,
  "data/processed/turf_metrics/turf_species_richness_exact.csv"
)

# Save potential species redistribution metrics
readr::write_csv(
  potential_metrics_combined,
  "data/processed/turf_metrics/turf_potential_metrics_exact.csv"
)
