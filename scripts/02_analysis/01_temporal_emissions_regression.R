# TEMPORAL AND EMISSIONS SCENARIO REGRESSION ----------------------------

# Goal: examine how habitat suitability changes relative to
# current conditions across periods and emission scenarios.

# three separate linear regression models are fitted for the three metrics:
#   1. Mean HSI
#   2. Percent suitable habitat
#   3. Target species richness

# all models use Conley SE's with a spatial cutoff of 100 km
# to account for spatial dependence in observations

# Outputs:
#   - Regression table comparing changes across periods and scenarios.
#   - Combined figure showing estimated changes of all three metrics 
#   relative to current conditions and their 95% confidence intervals.
#
# PACKAGES --------------------------------------------------------------------

library(dplyr)
library(tidyr)
library(fixest)
library(sf)
library(ggplot2)
library(modelsummary)
library(patchwork)

#directory for regression table and the combined figure
dir.create("outputs/thesis_figures", recursive = TRUE, showWarnings = FALSE)

# LOAD DATA -------------------------------------------------------------------

#load cleaned Mexican TURF polygons to get their coordinates
turfs <- st_read("data/turfs/mex_turfs_combined.gpkg")

#load habitat suitability metrics for each TURF-specie-scenario combination
turf_metrics <- readr::read_csv(
  "data/processed/turf_metrics/turf_species_metrics_exact.csv",
  show_col_types = FALSE
)

#load target spceies richness for each turf-scenario combination
richness <- readr::read_csv(
  "data/processed/turf_metrics/turf_species_richness_exact.csv",
  show_col_types = FALSE
)

# TURF COORDINATES FOR CONLEY STANDARD ERRORS ---------------------------------
#get longitude and latitude of each turf centroid

turf_coords <- turfs %>%
  select(sub_id) %>%
  st_transform(6933) %>% #transform to an equal area CRS 
  group_by(sub_id) %>% #group rows sharing the same subID (same polygon)
  summarise() %>% #collapse grouped geometries into one per subID
  st_centroid() %>% #calculate centroid of each turf polygon
  st_transform(4326) %>% #convert coords from meters to long and lat
  mutate(
    longitude = st_coordinates(.)[, 1], #extract long into a new column
    latitude = st_coordinates(.)[, 2] #extract lat into a new column
  ) %>%
  st_drop_geometry() #remove geometry,keep only long and lat

# PREPARE REGRESSION DATA --------------------------------------------------

regression_data <- turf_metrics %>%
  #group observations by TURF-species combination
  group_by(sub_id, aphia_id) %>%
  #calculate changes in both mean HSI and percent suitable, relative to current
  mutate(
    delta_hsi = mean_hsi - mean_hsi[scenario == "current"],
    delta_percent = percent_suitable - percent_suitable[scenario == "current"]
  ) %>%
  #keep only the future projections
  filter(scenario != "current") %>%
  #reshape data so both metrics share one column of change values
  pivot_longer( 
    cols = c(delta_hsi, delta_percent),
    names_to = "metric",
    values_to = "change"
  ) %>%
  mutate(
    metric = sub("delta_", "", metric), #remove delta_ from metric names
    period = factor(sub(".*_", "", scenario)), #extract projection year
    rcp = factor(
      sub("_.*", "", scenario), #extract emission scenario
      #treat rcps as categories and set rcp26 as reference
      levels = c("rcp26", "rcp45", "rcp85") 
    )
  ) %>%
  left_join(turf_coords, by = "sub_id") %>% #attach TURF coordinates
  ungroup() #remove grouping by TURF and species

# MEAN HSI REGRESSION ---------------------------------------------------------

#retain mean HSI observations 
hsi_regression <- regression_data %>%
  filter(metric == "hsi") 

#fit an OLS regression
#no intercept or fixed effects
#estimate baseline changes under rcp1-2.6 for each period 
#and additional changes under higher emission scenarios 
hsi_model <- feols(
  change ~ 0 + period + period:rcp,
  data = hsi_regression,
  vcov = conley(100) ~ latitude + longitude #account for spatial dependence 
)

# PERCENT SUITABLE HABITAT REGRESSION -----------------------------------------

#same as above, for percent suitable habitat
percent_regression <- regression_data %>%
  filter(metric == "percent")

percent_model <- feols(
  change ~ 0 + period + period:rcp,
  data = percent_regression,
  vcov = conley(100) ~ latitude + longitude
)
# SPECIES RICHNESS REGRESSION -------------------------------------------------

#calculate changes in traget species richness relative to current 
richness_regression <- richness %>%
  group_by(sub_id) %>%
  mutate(
    change = species_richness - species_richness[scenario == "current"]
  ) %>%
  filter(scenario != "current") %>% #retain only future projections
  mutate(
    period = factor(sub(".*_", "", scenario)), #extract year
    rcp = factor(
      sub("_.*", "", scenario), #extract emission scenario
      levels = c("rcp26", "rcp45", "rcp85") #set reference 
    )
  ) %>%
  left_join(turf_coords, by = "sub_id") %>% #attach coordinates
  ungroup()

#fit the same OLS regression model 
richness_model <- feols(
  change ~ 0 + period + period:rcp,
  data = richness_regression,
  vcov = conley(100) ~ latitude + longitude
)

# REGRESSION TABLE ------------------------------------------------------------

# combine the three regressions into one table
models <- list(
  "Mean HSI" = hsi_model,
  "Percent suitable" = percent_model,
  "Species richness" = richness_model
)

# assigning labels to regression coefficients
coefficient_labels <- c(
  "period2050" = "2050: SSP1-2.6 vs Current",
  "period2100" = "2100: SSP1-2.6 vs Current",
  "period2050:rcprcp45" = "2050: SSP2-4.5 vs SSP1-2.6",
  "period2100:rcprcp45" = "2100: SSP2-4.5 vs SSP1-2.6",
  "period2050:rcprcp85" = "2050: SSP5-8.5 vs SSP1-2.6",
  "period2100:rcprcp85" = "2100: SSP5-8.5 vs SSP1-2.6"
)

# Export regression table in latex format
modelsummary(
  models,
  coef_map = coefficient_labels,
  stars = TRUE,
  statistic = "({std.error})",
  gof_omit = "AIC|BIC|Log.Lik|RMSE",
  output = "outputs/thesis_figures/h2_regression_table.tex"
)