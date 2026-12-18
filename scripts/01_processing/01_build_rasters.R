# BUILD AQUAX RASTERS -----------------------------------------------------------

# Goal:
# Convert AquaX SDM tables into GeoTIFF rasters covering
# Latin American EEZs, including Mexico, Central America, and South America.

# Outputs: 
# - One GeoTIFF raster per species per scenario
# - a CSV containing the hsi cutoff for each species

# PACKAGES ---------------------------------------------------------------------

library(terra) #create, crop and export rasters
library(sf) #read and handle EEZ polygons

# FILE PATHS -------------------------------------------------------------------
# defining locations of input and output files 

sdm_folder <- "data/raw/2026_Sabira_JC_VILLASENOR_2/SDM"

mexico_eez_file <- "data/eez_v12.gpkg"

#where rasters will be saved
raster_output_folder <- "data/processed/sdm_rasters"

cutoff_output_file <- "data/processed/sdm_cutoffs.csv"

# LOAD STUDY AREA EEZS ---------------------------------------------------------
# load all EEZs polygons from the GeoPackage 
# This is used to see if species equatorward range edge extends beyond mexico


all_eez <- st_read(mexico_eez_file, layer = "eez_v12")

countries <- c(
  "Mexico",
  "Belize",
  "Guatemala",
  "El Salvador",
  "Honduras",
  "Nicaragua",
  "Costa Rica",
  "Panama",
  "Colombia",
  "Venezuela",
  "Guyana",
  "Suriname",
  "Brazil",
  "Ecuador",
  "Peru",
  "Chile",
  "Argentina",
  "Uruguay"
)

#Keep EEZ polygons associated with at least one selected country
#checking all three sovreign fields to account for shared areas
study_eez <- all_eez |>
  dplyr::filter(
    SOVEREIGN1 %in% countries |
      SOVEREIGN2 %in% countries |
      SOVEREIGN3 %in% countries
  )

# LIST SDM FILES ---------------------------------------------------------------
# Create a list of all SDM files to be processed later 

sdm_files <- list.files(
  path = sdm_folder,
  pattern = "\\.Rdata$", # keep files ending in .Rdata
  full.names = TRUE #store complete file path 
)

# FUNCTION: get_aphia_id -------------------------------------------------------
# extract the aphiaID from the filename to use it later when saving

get_aphia_id <- function(file) {
  filename <- basename(file) #basename removes the directory path
  aphia_id <- gsub("FINAL_EMSDM_EMMEAN_SP_", "", filename) #keep only aphiaID.Rdata
  aphia_id <- gsub(".Rdata", "", aphia_id, fixed = TRUE) #keep only aphiaID
  return(aphia_id)
}

# FUNCTION: load_species_sdm ---------------------------------------------------
# load a specie SDM, standardize variable names 

load_species_sdm <- function(file) {
  load(file) 
  sdm <- FINALEMMEAN #now finalemmean is saved as sdm 

  #renaming all variables to lowercase
  # standardize variable names
  sdm <- janitor::clean_names(sdm)
  return(sdm)
}

# FUNCTION: build_scenario_raster ----------------------------------------------

build_scenario_raster <- function(sdm, scenario) {
  
  #keep only x, y and HS values for selected scenario
  scenario_data <- sdm[, c("x", "y", scenario)]
  # Standardize HSI to 0–1 scale
  scenario_data[[scenario]] <- scenario_data[[scenario]] / 1000
  #convert x,y and HS values into SpatRaster
  scenario_raster <- rast(
    scenario_data,#defined above
    type = "xyz",
    crs = "EPSG:4326"
  )
  
  return(scenario_raster)
}

# FUNCTION: crop_to_eez --------------------------------------------------------
#crop SDMS to the extent of the EEZs

crop_to_eez <- function(raster, eez) {
  cropped_raster <- crop(raster, vect(eez))
  return(cropped_raster)
}

# FUNCTION: save_scenario_raster -----------------------------------------------

save_scenario_raster <- function(raster, filename) {
  #combine output folder and filename to create the file path
  output_file <- file.path(
    raster_output_folder,
    filename
  )
  #save, and allow overwriting
  writeRaster(
    raster,
    output_file,
    datatype = "FLT8S",
    overwrite = TRUE
  )
  
}

# FUNCTION: process_species ----------------------------------------------------
#take one species SDM file, generate and save seven rasters, and 
#return its AphiaID and HSI cutoff

process_species <- function(file) {
  
  aphia_id <- get_aphia_id(file) #takes full file name and extracts aphiaID
  
  sdm <- load_species_sdm(file) #loads file, renames columns and returns it as sdm
  
  cutoff <- unique(sdm$cutoff)/1000 #extract cutoff
  
  scenarios <- c( #create list of scenarios 
    "current",
    "rcp26_2050",
    "rcp26_2100",
    "rcp45_2050",
    "rcp45_2100",
    "rcp85_2050",
    "rcp85_2100"
  )
  
  for (scenario in scenarios) { #loop over scenarios
    
    scenario_raster <- build_scenario_raster( #build the raster
      sdm,
      scenario
    )
    
    study_raster <- crop_to_eez( #crop to eez's
      scenario_raster,
      study_eez
    )
    
    filename <- paste0( #build file name with aphia and scenario 
      aphia_id,
      "_",
      scenario,
      ".tif"
    )
    
    save_scenario_raster( #save cropped raster as GeoTIFF
      study_raster,
      filename
    )
    
  }
  
  #return one cutoff record per species for the final cutoff table
  return(
    data.frame(
      aphia_id = aphia_id,
      cutoff = cutoff
    )
  )
  
}

# PROCESS ALL SPECIES ----------------------------------------------------------
#apply process_species() to every SDM file 

# Build, crop and save SDM rasters for all species and scenarios.
# Collect the cutoff data frame returned for each species.
processed_species <- lapply(
  sdm_files,
  process_species
)

# Combine species-specific cutoffs into a single table
species_cutoffs <- dplyr::bind_rows(processed_species)

# Export cutoff table
readr::write_csv(
  species_cutoffs,
  cutoff_output_file
)
  
  