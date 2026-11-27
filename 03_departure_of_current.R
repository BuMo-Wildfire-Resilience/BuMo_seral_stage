# # departure from VRI 2025?

# set up libraries
library(sf)
library(terra)
library(dplyr)
library(ggplot2)


# set up data folders # note these are shared with other github repos for BuMo project 
DataDir <- '../BuMo_data_prep/data'
spatialDir <- fs::path(DataDir,'spatial')

OutDir <- '../BuMo_data_prep/out'
dataOutDir <- file.path(OutDir,'data')
spatialOutDir <- file.path(OutDir,'spatial')

# read in aoi with 50 km buffer
aoi <-  st_read(file.path(spatialDir, "AOI_50k.gpkg"))
aoi_wkt <- st_as_text(st_as_sfc(st_bbox(aoi)))

# read in the established averages from approach 1
est_prop <- read.csv(fs::path(dataOutDir, "expected_prop_bumofire_regime.csv"))

# check if file already exists otherwise 
if(file.exists(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25qgis1.gpkg"))){
    
    # read in VRI 
    #vri_data <- st_read(fs::path('../../../00_data/base_vector/bc/VRI', 'VEG_COMP_LYR_R1_POLY_2025.gdb'))
    gdb <- fs::path('../../../00_data/base_vector/bc/VRI', 'VEG_COMP_LYR_R1_POLY_2025.gdb')
    
    # 1. See which layers the gdb holds and what CRS each one uses
    lyrs <- st_layers(gdb)
    layer_name <- "VEG_COMP_LYR_R1_POLY"
    layer_crs  <- lyrs$crs[[which(lyrs$name == layer_name)]]
    
    # Read only the features that intersect the AOI
    vri <- st_read(gdb, layer = layer_name, wkt_filter = aoi_wkt)
    vri_sub <- vri |> 
      select(any_of(c("BCLCS_LEVEL_1", "BCLCS_LEVEL_2", "BCLCS_LEVEL_3",
                      "BEC_ZONE_CODE",  "BEC_SUBZONE", "BEC_VARIANT",
                      "SPECIES_CD_1", "SPECIES_PCT_1", "PROJ_AGE_1", "PROJ_AGE_CLASS_CD_1",
                      "SPECIES_CD_2", "SPECIES_PCT_2", "PROJ_AGE_2", "PROJ_AGE_CLASS_CD_2" )))
    
    # clip to AOI perimeter
    becfr_vri <- st_intersection(aoi, vri_sub) 
    becfr_vri <- becfr_vri |> 
      select(-"AOI") |> 
      st_buffer(dist = 0) 
      
    #st_write(becfr_vri, fs::path(spatialOutDir, "BuMo_vri2025_clip.gpkg"))
    
    # intersect with the bec_hnfr layer 
    # read in teh prepared file 
    becfr <-st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask.gpkg"))
    becfr <- becfr |> 
      select(-c("AOI", "ZONE"))
    
    
    #intersect forested fire regimes and vri to get age of polygons 
    all <- st_intersection(becfr, becfr_vri) 
    #st_write(all, fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25.gpkg"))

} 

# also generated in QGIS - which gave a more topological corect version. 
all <- st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25qgis1.gpkg"))

# TODO - track down a copy of HFLB with catergories (converted, harvested, natural disturbed and need to convert 
# converted to age class 0 prioir to calcs )
                             
all <- all |> 
  select(-c("AOI", "AOI_2", "fid_2")) |> 
  rowwise() |> 
  mutate(MAP_LABEL_VRI = paste0(BEC_ZONE_CODE, BEC_SUBZONE, BEC_VARIANT)) |> 
  ungroup() |> 
  select(-BEC_ZONE_CODE, -BEC_SUBZONE, -BEC_VARIANT) |> 
  mutate(area_ha_int =round(as.numeric(st_area(geom) * 0.0001),3)) |> 
  mutate(MAP_LABEL_VRI = stringr::str_remove(MAP_LABEL_VRI, "NA$")) |> 
  mutate(matched_vri = ifelse(MAP_LABEL == MAP_LABEL_VRI, TRUE, FALSE))
  
# # check how many 
# aa <- all |> 
#   st_drop_geometry() |> 
#   group_by(matched_vri) |> 
#   count()
# 
# st_write(all, fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25TEST2.gpkg"))

# convert to df and calculate the area / proportions
alldf <- all |> 
  st_drop_geometry() |> 
  filter(area_ha_int > 0) |> 
  filter(!is.na(PROJ_AGE_1)) |>
  select(-c(SPECIES_CD_1, SPECIES_PCT_1,SPECIES_CD_2, SPECIES_PCT_2,PROJ_AGE_2,PROJ_AGE_CLASS_CD_2)) 
  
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



# assign the age classes base on BEC zone (original BEC not VRI 2025)

alldf <- alldf |> 
  left_join(fire_regime_bec, by = c("MAP_LABEL", "HNFR")) |>
  mutate(
    age_class = case_when(
      is.na(early_mid)         ~ NA_character_,
      is.na(PROJ_AGE_1)        ~ NA_character_,
      PROJ_AGE_1 < early_mid   ~ "Young",
      PROJ_AGE_1 < mid_mature  ~ "Mid",
      PROJ_AGE_1 < mature_old  ~ "Mature",
      TRUE                     ~ "Old"
    ),
    age_class = factor(age_class, levels = c("Young", "Mid", "Mature", "Old"))
  )

nrow(alldf)

# group by BEC, age class 
# remove rows that age_class = NA - this drops most of teh mismatched BEC zones
dfsum <- alldf |> 
  group_by(HNFR, MAP_LABEL, matched, age_class) |> 
  summarise(area_sum = sum(area_ha_int)) |> 
  filter(!is.na(age_class))


zone_sum <- dfsum |> 
  group_by(HNFR, age_class) |> 
  summarise(zone_sum = sum(area_sum))

zone_props <- zone_sum |>
  mutate(prop = zone_sum / sum(zone_sum)) |>
  ungroup()

# #generate the proportion of each age class by HNFR 
# zone_props |>
#   select(HNFR, age_class, prop) |>
#   tidyr::pivot_wider(names_from = age_class, values_from = prop, values_fill = 0) |>
#   mutate(across(-HNFR, ~ round(.x * 100, 1)))
# 



# compare this to the existing proportions 
est_prop

zone_props



comparison <- est_prop |>
  select(fire_zone, age_class,
         hist_mean = mean, hist_sd = sd, hist_min = min, hist_max = max) |>
  mutate(age_class = factor(age_class, levels = lvls)) |>
  inner_join(
    zone_props |>
      ungroup() |>
      select(fire_zone = HNFR, age_class, vri_prop = prop) |>
      mutate(age_class = factor(age_class, levels = lvls)),
    by = c("fire_zone", "age_class")
  ) |>
  mutate(
    deviation    = vri_prop - hist_mean,     # proportion; × 100 gives percentage points
    rel_dev      = deviation / hist_mean,    # relative to the historic mean
    z            = deviation / hist_sd,
    within_range = vri_prop >= hist_min & vri_prop <= hist_max
  ) |>
  arrange(fire_zone, age_class)

comparison

# plot the comparisons in bar plots + SE
ggplot(comparison, aes(x = age_class)) +
  geom_errorbar(aes(ymin = pmax(hist_mean - hist_sd, 0),
                    ymax = pmin(hist_mean + hist_sd, 1)),
                width = 0.2, colour = "grey40") +
  geom_point(aes(y = hist_mean, shape = "Historic mean ± SD"), size = 3, colour = "grey30") +
  geom_point(aes(y = vri_prop, shape = "VRI 2025"), size = 3.5, colour = "#D55E00") +
  facet_wrap(~ fire_zone, labeller = labeller(fire_zone = function(x) paste("Zone", x))) +
  scale_y_continuous(labels = scales::percent) +
  scale_shape_manual(values = c("Historic mean ± SD" = 16, "VRI 2025" = 18)) +
  labs(x = NULL, y = "Proportion of area", shape = NULL,
       title = "Current (VRI 2025) vs historic age-class proportions") +
  theme_minimal() +
  theme(legend.position = "bottom")

# plot the comparisons in deviation from historic 
ggplot(comparison, aes(x = age_class, y = deviation * 100, fill = deviation > 0)) +
  geom_col() +
  geom_hline(yintercept = 0, colour = "grey30") +
  facet_wrap(~ fire_zone, labeller = labeller(fire_zone = function(x) paste("Zone", x))) +
  scale_fill_manual(values = c(`TRUE` = "#0072B2", `FALSE` = "#D55E00"),
                    labels = c(`TRUE` = "More than historic", `FALSE` = "Less than historic")) +
  labs(x = NULL, y = "Deviation from historic mean (percentage points)", fill = NULL) +
  theme_minimal() +
  theme(legend.position = "bottom")


