#02:_approach_1

# estimate the fire cycles from published estimates. 

# convert the long term fire cycles to expected seral amounts based on survivorship model 
# estimate range of confidence


# set up libraries
library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(tidyr)


# set up data folders # note these are shared with other github repos for BuMo project 
DataDir <- '../BuMo_data_prep/data'

spatialDir <- fs::path(DataDir,'spatial')

OutDir <- '../BuMo_data_prep/out'
dataOutDir <- file.path(OutDir,'data')
spatialOutDir <- file.path(OutDir,'spatial')


# read in teh prepared file 
becfr <-st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask.gpkg"))


# # check teh size of the false bec units 
# aa <- becfr |>
#   st_drop_geometry() |> 
#   dplyr::select("matched", "area_Ha")
# 
# max_area <- 100  # only show polygons up to 50 ha
# 
# aa |>
#   dplyr::filter(area_Ha <= max_area) |>
#   ggplot(aes(x = area_Ha, fill = matched)) +
#   geom_histogram(binwidth = 1, boundary = 0, colour = "white") +
#   facet_wrap(~ matched, ncol = 1, labeller = label_both, scales = "free_y") +
#   labs(x = "Area (ha)", y = "Count") +
#   theme_minimal() +
#   theme(legend.position = "none")
# 
# 
# most of the FALSE flagged bec zones are very small in size -
# TODO: decided how to deal with these - for now they will be dropped and % area values based on only confirmed bec options 


# Create a central table with the base line areas and values per HNFR

bdf <- becfr |> 
  st_drop_geometry() |> 
  filter(matched == TRUE) |> 
  select(-AOI, -ZONE) |> 
  group_by(HNFR, MAP_LABEL, HNFR_table) |> 
  summarise(becfr_area_ha = sum(area_Ha))


bdf <- bdf |> 
  group_by(HNFR) |> 
  mutate(hnfr_total_ha = sum(becfr_area_ha)) |> 
  ungroup() |> 
  rowwise() |> 
  mutate(becfr_percent_hnfr = round((becfr_area_ha/hnfr_total_ha)*100,1))

# Table contains 
# HNFR  - fire regime
# MAP_LABEL - bec zone
# HNFR_table - fires-regime
# becfr_area_ha - area of the bec zone 
# hnfr_total_ha - total area of HNFR group 
# becfr_percent_hnfr - the percent the bec zone contributes to HNFR total  

write.csv(bdf, fs::path(dataOutDir, "bumo50k_forest_bec_hnfr_area_pc.csv"))

########################################################################
# Create a Survivorship curve function

# Proportion of a population in each age class under a Weibull distribution
#   Y, M, O : age thresholds for Young/Mid, Mid/Mature, Mature/Old (Y < M < O)
#   b       : fire cycle - input by tables
#   c       : Weibull shape parameter - using 0.1 as start. 

age_class_props <- function(Y, M,O, b, c) {
  S <- function(x) exp(-(x / b)^c)   # Weibull survival function
  
  data.frame(
    Young  = 1 - S(Y),
    Mid    = S(Y) - S(M),
    Mature = S(M) - S(O),
    Old    = S(O)
  )
}

# set up tables by fire regime and by bec zones 

# input the BEC serel stage table- not this also includes so variability over groups 

fire_regime <- tibble::tribble(
  ~fire_zone, ~bec_group,                                              ~early_mid, ~mid_mature, ~mature_old,
  "4a",       "SBPS/SBS-Dry (SBPSmc, SBSdk, SBSdw3)",                   40,         100,         140,
  "4b",       "SBS Moist (SBSmc2, SBSmc3)",                             40,         100,         140,
  "6a",       "ICH Moist (ICHmc1, ICHmc2)",                             40,         100,         250,
  "6b",       "ESSF Moist (ESSFmc, ESSFmcw)",                           40,         120,         250,
  "7",        "ESSF Moist (ESSFmv1, ESSFmv3)",                          40,         120,         250,
  "7",        "SBS Wet (SBSwk3)",                                       40,         100,         140,
  "8",        "ESSF Moist (ESSFmk, ESSFmkw) and ESSF Wet (ESSFwv)",     40,         120,         250,
  "8",        "Coast Moist (CWHws1) and Coast Wet (CWHws2)",            40,          80,         250,
  "8",        "High Elevation (parkland and alpine variants)",          NA,          NA,          NA
) |>
  mutate(
    Young  = if_else(is.na(early_mid), "Not calculated", paste0("<", early_mid)),
    Mid    = if_else(is.na(early_mid), NA, paste0(early_mid, "-", mid_mature)),
    Mature = if_else(is.na(early_mid), NA, paste0(mid_mature, "-", mature_old)),
    Old    = if_else(is.na(early_mid), NA, paste0(">", mature_old))
  )


# create a table based on zone age class 
fire_regime_bec <-  tibble::tribble(
  ~MAP_LABEL, ~HNFR, ~confident,   ~early_mid, ~mid_mature, ~mature_old,
  "SBPSmc",   "4a",        TRUE,      40,         100,         140,
  "SBSdk",    "4a",        TRUE,      40,         100,         140,
  "SBSdw3",   "4a",        TRUE,      40,         100,         140,
  "SBSdw2",   "4a",        FALSE,     40,         100,         140,
  "SBPSxc",   "4a",        FALSE,     40,         100,         140,
  "SBPSdc",   "4a",        FALSE,     40,         100,         140,
  "MSxv",     "4a",        FALSE,     40,         100,         140,
  "SBSmc2",   "4b",        TRUE,      40,         100,         140,
  "SBSmc3",   "4b",        TRUE,      40,         100,         140,
  "SBPSmk",   "4b",        FALSE,     40,         100,         140,
  "SBSmk1",   "4b",        FALSE,     40,         100,         140,
  "ICHmc1",   "6a",        TRUE,       40,         100,         250,
  "ICHmc2",   "6a",        TRUE,       40,         100,         250,
  "ESSFmc",   "6b",        TRUE,       40,         120,         250,
  "ESSFmcw",  "6b",        TRUE,       40,         120,         250,
  "ESSFxv1",  "6b",        FALSE,       40,         120,         250,
  "ESSFxvp",  "6b",        FALSE,       40,         120,         250,
  "ESSFmv1",  "7",         TRUE,        40,         120,         250,
  "ESSFmv3",  "7",         TRUE,        40,         120,         250,
  "SBSwk3",   "7",         TRUE,       40,         100,         140,
  "SBSwk3a",  "7",         TRUE,       40,         100,         140,
  "BWBSdk",   "7",         FALSE,       40,         100,         140,
  "CWHds2",   "7",         FALSE,       40,         100,         140,
  "ESSFmk",   "8",         TRUE,       40,         120,         250,
  "ESSFmkw",  "8",        TRUE,        40,         120,         250,
  "ESSFwv",   "8",         TRUE,       40,         120,         250,
  "ESSFwvw",  "8",         FALSE,       40,         120,         250,
  "ESSFmw",   "8",        FALSE,        40,         120,         250,
  "CWHws1",   "8",         TRUE,       40,          80,         250,
  "CWHws2",   "8",         TRUE,       40,          80,         250,
  "MHmm1",    "8",         FALSE,       40,          80,         250,
  "MHmm2",    "8",         FALSE,       40,          80,         250,
  "CWHms2",   "8",         FALSE,       40,          80,         250,
  "CWHvm1",   "8",         FALSE,       40,          80,         250,
  "CWHvm2",   "8",         FALSE,       40,          80,         250,
  "MHmmp",    "8",         FALSE,       NA,          NA,          NA,
  "BAFAun",   "8",         FALSE,       NA,          NA,          NA,
  "BAFAunp",  "8",         FALSE,       NA,          NA,          NA,
  "CMAun",    "8",        FALSE,        NA,          NA,          NA,
  "CMAunp",   "8",         FALSE,       NA,          NA,          NA,
  "ESSFmcp",  "8",         FALSE,       NA,          NA,          NA,
  "ESSFmkp",  "8",         FALSE,       NA,          NA,          NA,
  "ESSFmvp",  "8",         FALSE,       NA,          NA,          NA,
  "ESSFwvp",  "8",         FALSE,       NA,          NA,          NA
) |>
  mutate(
    Young  = if_else(is.na(early_mid), "Not calculated", paste0("<", early_mid)),
    Mid    = if_else(is.na(early_mid), NA, paste0(early_mid, "-", mid_mature)),
    Mature = if_else(is.na(early_mid), NA, paste0(mid_mature, "-", mature_old)),
    Old    = if_else(is.na(early_mid), NA, paste0(">", mature_old))
  )





#############################################################################3
# input the fire regime estimates 
#############################################################################

## Run analysis based on Expected Fire cycle (per zone)

# 1. The b range to test in each zone - based on expected fire cycles 
b_ranges <- tribble(
  ~fire_zone, ~b_min, ~b_max, ~b_step,
  "4a",        35,     70,    10,
  "4b",        70,     120,    10,
  "6a",        120,    1000,    20,
  "6b",       120,     250,    20,
  "7",        250,     500,    20,
  "8",        500,     1000,  20
)

# 2. Expand each range into one row per b value
b_grid <- b_ranges |>
  reframe(b = seq(b_min, b_max, by = b_step), .by = fire_zone)

# 3. Join to the zones, add the c values, and run the function
results <- fire_regime |>
  filter(!is.na(early_mid)) |>
  select(fire_zone, bec_group, early_mid, mid_mature, mature_old) |>
  inner_join(b_grid, by = "fire_zone", relationship = "many-to-many") |>
  mutate(
    c = 0.1,
    age_class_props(early_mid, mid_mature, mature_old, b, c)
  )

# plot the range of values 
results_long <- results |>
  pivot_longer(Young:Old, names_to = "age_class", values_to = "prop") |>
  mutate(
    age_class = factor(age_class, levels = c("Young", "Mid", "Mature", "Old")),
    panel     = paste0("Zone ", fire_zone)
  )

p1 <- ggplot(results_long, aes(x = b, y = prop, colour = age_class)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.2) +
  facet_wrap(~ panel, labeller = label_wrap_gen(35), scales = "free_x") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  scale_colour_viridis_d(end = 0.9) +
  labs(
    x = "Weibull scale (b)",
    y = "Proportion of area",
    colour = "Age class",
    title = "Age-class proportions across b values by zone",
    subtitle = "c = 0.1"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

p1 





# # Full b range covering every zone
# b_all <- seq(min(b_grid$b), max(b_grid$b), by = 5)
# 
# # Run every zone over the full range
# results_full <- fire_regime |>
#   filter(!is.na(early_mid)) |>
#   select(fire_zone, bec_group, early_mid, mid_mature, mature_old) |>
#   crossing(b = b_all) |>
#   mutate(
#     c = 0.1,
#     age_class_props(early_mid, mid_mature, mature_old, b, c)
#   )
# 
# results_long <- results_full |>
#   pivot_longer(Young:Old, names_to = "age_class", values_to = "prop") |>
#   mutate(
#     age_class = factor(age_class, levels = c("Young", "Mid", "Mature", "Old")),
#     panel     = paste0("Zone ", fire_zone, ": ", bec_group)
#   )
# 
# # Grey boxes: from the left edge to each zone's b_min, and from b_max to the right edge
# shade <- results_long |>
#   distinct(panel, fire_zone) |>
#   inner_join(
#     b_grid |> summarise(b_min = min(b), b_max = max(b), .by = fire_zone),
#     by = "fire_zone"
#   ) |>
#   reframe(xmin = c(-Inf, b_max), xmax = c(b_min, Inf), .by = panel)
# 
# p2 <- ggplot(results_long, aes(x = b, y = prop, colour = age_class)) +
#   geom_rect(
#     data = shade,
#     aes(xmin = xmin, xmax = xmax, ymin = -Inf, ymax = Inf),
#     inherit.aes = FALSE, fill = "grey88"
#   ) +
#   geom_line(linewidth = 0.9) +
#   facet_wrap(~ panel, labeller = label_wrap_gen(35)) +
#   scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
#   scale_colour_viridis_d(end = 0.9) +
#   labs(
#     x = "Weibull scale (b)",
#     y = "Proportion of area",
#     colour = "Age class",
#     title = "Age-class proportions across b values by zone",
#     subtitle = "c = 0.1; grey = outside the zone's tested b range"
#   ) +
#   theme_minimal() +
#   theme(legend.position = "bottom")
# 
# p2 

#########################################################################3
## Summary of findings based on the range of values 

zone_summ <-  results |>
  pivot_longer(Young:Old, names_to = "age_class", values_to = "prop") |>
  mutate(age_class = factor(age_class, levels = c("Young", "Mid", "Mature", "Old"))) |>
  group_by(fire_zone, age_class) |>
  summarise(
    n      = n(),
    min    = min(prop),
    max    = max(prop),
    median = median(prop),
    mean   = mean(prop),
    sd     = sd(prop),
    se     = sd / sqrt(n),
    .groups = "drop"
  ) |>
  arrange(fire_zone, age_class)

# TODO: check how to estimate the SD correctly for this 
write.csv(zone_summ,  fs::path(dataOutDir, "expected_prop_bumofire_regime.csv"))


# compare proportions across fire regime zones  
ggplot(zone_summ, aes(x = fire_zone, y = mean, colour = age_class)) +
  geom_errorbar(aes(ymin = pmax(mean - sd, 0), ymax = pmin(mean + sd, 1)),
                width = 0.2, linewidth = 0.7) +
  geom_point(size = 3) +
  facet_wrap(~ age_class, nrow = 1) +
  scale_y_continuous(labels = scales::percent) +
  scale_colour_viridis_d(end = 0.9) +
  labs(x = "Fire regime zone", y = "Mean proportion of area (± SD)") +
  theme_minimal() +
  theme(legend.position = "none")

##############################################################################
#TODO:  Generate a BEC zone table based on the  disturbance freq (muliple sources)
# version 2 by bEC zone 

# check this with Don first 

library(tibble)

bec_key <- tribble(
  ~MAP_LABEL, ~HNFR_table, ~internal_aoi, ~fr_bumo_min, ~fr_bumo_max, ~fr_stev, ~fr_daust_min, ~fr_daust_max, ~fr_prov_guide,
  "SBPSmc",   "4a",        TRUE,           35,           70,           91,       NA,            NA,            100,
  "SBSdk",    "4a",        TRUE,           35,           70,           92,       63,            307,           125,
  "SBSdw3",   "4a",        TRUE,           35,           70,           NA,       NA,            NA,            125,
  "SBSdw2",   "4a",        FALSE,          35,           70,           NA,       NA,            NA,            125,  # placeholder for 50km buffer
  "SBPSxc",   "4a",        FALSE,          35,           70,           NA,       NA,            NA,            100,  # placeholder for 50km buffer
  "SBPSdc",   "4a",        FALSE,          35,           70,           NA,       NA,            NA,            100,  # placeholder for 50km buffer
  "MSxv",     "4a",        FALSE,          35,           70,           NA,       NA,            NA,            150,  # placeholder for 50km buffer
  "SBSmc2",   "4b",        TRUE,           70,           120,          124,      105,           596,           125,
  "SBPSmk",   "4b",        FALSE,          70,           120,          NA,       NA,            NA,            100,  # placeholder for 50km buffer
  "SBSmk1",   "4b",        FALSE,          70,           120,          NA,       NA,            NA,            125,  # placeholder for 50km buffer
  "ICHmc1",   "6a",        TRUE,           120,          NA,           NA,       NA,            NA,            200,
  "ICHmc2",   "6a",        TRUE,           120,          NA,           NA,       NA,            NA,            200,
  "ESSFmc",   "6b",        TRUE,           120,          250,          166,      NA,            NA,            200,
  "ESSFmcw",  "6b",        TRUE,           120,          250,          NA,       NA,            NA,            NA,
  "ESSFxv1",  "6b",        FALSE,          120,          250,          NA,       NA,            NA,            200,  # placeholder for 50km buffer
  "ESSFxvp",  "6b",        FALSE,          120,          250,          NA,       NA,            NA,            NA,   # placeholder for 50km buffer
  "BWBSdk",   "7",         FALSE,          250,          500,          NA,       NA,            NA,            100,  # placeholder for 50km buffer
  "ESSFmv1",  "7",         TRUE,           250,          500,          NA,       NA,            NA,            200,
  "ESSFmv3",  "7",         TRUE,           250,          500,          NA,       NA,            NA,            200,
  "SBSwk3",   "7",         TRUE,           250,          500,          NA,       114,           613,           125,
  "SBSwk3a",  "7",         FALSE,          250,          500,          NA,       114,           613,           125,  # placeholder for 50km buffer
  "CWHds2",   "7",         FALSE,          250,          500,          NA,       NA,            NA,            200,  # placeholder for 50km buffer
  "MHmm1",    "8",         FALSE,          500,          NA,           NA,       NA,            NA,            350,  # placeholder for 50km buffer
  "MHmm2",    "8",         TRUE,           500,          NA,           NA,       NA,            NA,            350,
  "MHmmp",    "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "CWHms2",   "8",         FALSE,          500,          NA,           NA,       NA,            NA,            200,  # placeholder for 50km buffer
  "CWHws1",   "8",         TRUE,           500,          NA,           NA,       NA,            NA,            200,
  "CWHws2",   "8",         TRUE,           500,          NA,           NA,       NA,            NA,            200,
  "CWHvm1",   "8",         FALSE,          500,          NA,           NA,       NA,            NA,            250,  # placeholder for 50km buffer
  "CWHvm2",   "8",         FALSE,          500,          NA,           NA,       NA,            NA,            250,  # placeholder for 50km buffer
  "ESSFmk",   "8",         TRUE,           500,          NA,           237,      NA,            NA,            200,
  "ESSFwv",   "8",         TRUE,           500,          NA,           220,      NA,            NA,            350,
  "ESSFmkw",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFwvw",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmw",   "8",         FALSE,          500,          NA,           NA,       NA,            NA,            200,  # placeholder for 50km buffer
  "BAFAun",   "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "BAFAunp",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "CMAun",    "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "CMAunp",   "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmcp",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmkp",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmvp",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA,
  "ESSFwvp",  "8",         TRUE,           500,          NA,           NA,       NA,            NA,            NA
)


head(bec_key)
head(fire_regime_bec)

# add and area column also 
bec_long <- bec_key |>
  pivot_longer(
    cols      = starts_with("fr_"),
    names_to  = "fr_source",
    values_to = "fri"
  )

# run through the types BuMO, stev, daust, prov_guide
# test with the bumo type first 



# 3. Join to the zones, add the c values, and run the function
results <- fire_regime_bec |>
  filter(!is.na(early_mid)) |>
  select(MAP_LABEL, HNFR, early_mid, mid_mature, mature_old) |>
  inner_join(bec_long, by = "MAP_LABEL", relationship = "many-to-many") |>
  mutate(
    c = 0.1,
    age_class_props(early_mid, mid_mature, mature_old, fri, c)
  )|> 
  select(-HNFR_table, -internal_aoi) |> 
  mutate(fr_type = stringr::str_extract(fr_source, "(?<=^fr_)[^_]+"))



## Add the area (deciden on how to calculate this - based on Don conversation
## calculate the areas weighted version for each fire regime. 

library(dplyr)
library(tidyr)
library(ggplot2)

age_lvls <- c("Young", "Mid", "Mature", "Old")
src_cols <- c(bumo = "#0072B2", stev = "#E69F00", daust = "#009E73", prov = "#CC79A7")

res_long <- results |>
  filter(!is.na(fri), !is.na(Young)) |>                 # drop missing FRI and High Elevation rows
  pivot_longer(Young:Old, names_to = "age_class", values_to = "prop") |>
  mutate(age_class = factor(age_class, levels = age_lvls))


#Plot 1: age-class proportions by zone and FRI source. Each point is the mean across all variants and values from that source, and the line runs from the minimum to the maximum.

zone_src_sum <- res_long |>
  group_by(HNFR, fr_type, age_class) |>
  summarise(mean = mean(prop), min = min(prop), max = max(prop), n = n(), .groups = "drop")

ggplot(zone_src_sum, aes(x = age_class, y = mean, colour = fr_type)) +
  geom_pointrange(aes(ymin = min, ymax = max), position = position_dodge(width = 0.6)) +
  facet_wrap(~ HNFR, labeller = labeller(HNFR = function(x) paste("Zone", x))) +
  scale_y_continuous(labels = scales::percent) +
  scale_colour_manual(values = src_cols) +
  labs(x = NULL, y = "Proportion of area", colour = "FRI source",
       title = "Modelled age-class proportions by zone and FRI source",
       subtitle = "Point = mean; line = min to max across variants") +
  theme_minimal() +
  theme(legend.position = "bottom")




######################################################
# review the varaibility across the data input types


fri_inputs <- results |>
  filter(!is.na(fri)) |>
  distinct(MAP_LABEL, HNFR, fr_type, fri)

ggplot(fri_inputs, aes(x = fri, y = MAP_LABEL, colour = fr_type)) +
  geom_line(aes(group = interaction(MAP_LABEL, fr_type)),
            position = position_dodge(width = 0.5), linewidth = 1) +
  geom_point(position = position_dodge(width = 0.5), size = 2) +
  facet_grid(HNFR ~ ., scales = "free_y", space = "free_y") +
  scale_colour_manual(values = src_cols) +
  labs(x = "Fire return interval, b (years)", y = NULL, colour = "FRI source",
       title = "FRI inputs by BEC variant") +
  theme_minimal() +
  theme(legend.position = "bottom", strip.text.y = element_text(angle = 0))

# plot 3
var_src <- res_long |>
  group_by(HNFR, MAP_LABEL, fr_type, age_class) |>
  summarise(prop = mean(prop), .groups = "drop")

ggplot(var_src, aes(x = MAP_LABEL, y = prop, fill = age_class)) +
  geom_col(width = 0.8) +
  facet_grid(fr_type ~ HNFR, scales = "free_x", space = "free_x") +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_viridis_d(end = 0.7) +
  labs(x = NULL, y = "Proportion of area", fill = "Age class",
       title = "Age-class composition by variant and FRI source") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5),
        legend.position = "bottom")


###############################################################

#calculate the median, safe low and safe high values then 1.5 x below and 1.5x above.
# Cap at 0 and 100%






