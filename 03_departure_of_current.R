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

# location of the natural age class maps # 2024 and 2010

nac_dir <- fs::path('../BuMo_Analysis/Age_class_analysis/sync-download')

list.files('../BuMo_Analysis/Age_class_analysis/sync-download')

# 2024 fires 






# check if file already exists otherwise 
if(!file.exists(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25int1.gpkg"))){
    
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
      select(-c("ZONE"))
    
    #intersect forested fire regimes and vri to get age of polygons 
    all <- st_intersection(becfr, becfr_vri) 
    #st_write(all, fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25.gpkg"))
} 

# also generated in QGIS - which gave a more topological correct version. 
all <- st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25int1.gpkg"))

# decided that NA ages are classed as 0 
all <- all |> 
  select(-any_of(c("AOI", "BEC_ZONE_CODE", "BEC_SUBZONE", "BEC_VARIANT",
            "SPECIES_CD_2", "SPECIES_PCT_2", "PROJ_AGE_2", "PROJ_AGE_CLASS_CD_2")))|> 
  mutate(area_ha_int =round(as.numeric(st_area(geom) * 0.0001),3)) |> 
  mutate(subzone = sub("[0-9].*$", "", MAP_LABEL)) |> 
  select(BCLCS_LEVEL_2, HNFR, subzone, MAP_LABEL, HNFR_table, matched , SPECIES_CD_1, PROJ_AGE_1,area_ha_int) |> 
  filter(is.na(BCLCS_LEVEL_2) | BCLCS_LEVEL_2 != "W")

  #unique(all$BCLCS_LEVEL_2)

# drop all the units where matched = FALSE - these are excluded as mapped BEC units differ from 
all <- all |> 
  filter(matched == TRUE) |> 
  select(-matched)

# # # check the HNFR and HNFR_table are matched
# all1 <- all |>
#   rowwise() |>
#   mutate(mm = ifelse(HNFR ==HNFR_table, TRUE, FALSE))
# 
#st_write(all, fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask_vri25TEST3.gpkg"), append = FALSE)


# convert to df and calculate the area / proportions
alldf <- all |> 
  st_drop_geometry() |> 
  filter(area_ha_int > 0) |> 
  mutate(PROJ_AGE_1 = ifelse(is.na(PROJ_AGE_1), 0, PROJ_AGE_1)) |> 
  select(- BCLCS_LEVEL_2, -HNFR, -SPECIES_CD_1)


# Read in the main age class table based on zone age class 
fire_regime_bec <- read.csv(fs::path(dataOutDir, "bumo50k_bec_age_class.csv")) |> 
  select(-X)

# assign the age classes base on BEC zone (original BEC not VRI 2025)
age_levels <- c("Young", "Mid", "Mature", "Old")

# ---- Assign age classes (original BEC breaks, not VRI 2025 BEC) ---------------------
alldf <- alldf |>
  left_join(fire_regime_bec, by = c("MAP_LABEL", "subzone", "HNFR_table")) |>
  mutate(
    age_class = case_when(
      is.na(early_mid)         ~ NA_character_,   # no breaks (not calculated / failed join)
      PROJ_AGE_1 < early_mid   ~ "Young",
      PROJ_AGE_1 < mid_mature  ~ "Mid",
      PROJ_AGE_1 < mature_old  ~ "Mature",
      TRUE                     ~ "Old"
    ),
    age_class = factor(age_class, levels = age_levels)
  )

# # Check: area with no age class (should only be "Not calculated" units)
# alldf |>
#   filter(is.na(age_class)) |>
#   group_by(MAP_LABEL, HNFR_table) |>
#   summarise(area_ha = sum(area_ha_int), .groups = "drop") |>
#   arrange(desc(area_ha))

# ---- Area and proportion by subzone and age class -----------------------------------
zone_props <- alldf |>
  filter(!is.na(age_class)) |>
  group_by(HNFR_table, subzone, age_class) |>
  summarise(zone_sum = sum(area_ha_int), .groups = "drop") |>
  complete(nesting(HNFR_table, subzone), age_class, fill = list(zone_sum = 0)) |>
  group_by(HNFR_table, subzone) |>
  mutate(prop = zone_sum / sum(zone_sum) * 100) |>          # percent
  ungroup()

# ---- Expected ranges (approach 1, by subzone, in %) ------------------------
est <- read.csv(file.path(dataOutDir, "bumo50k_subzone_approach1_estimates.csv")) |>
  mutate(HNFR_table = as.character(HNFR_table))



# Likelihood categories (CEF Forest Biodiversity Protocol, 2020)
lik_breaks <- c(0, 0.10, 0.33, 0.66, 0.90, 1)
lik_labels <- c("Very Low", "Low", "Moderate", "High", "Very High")

# ---- Compare new proportions with expected --------------------------------------
comparison <- zone_props |>
  transmute(
    subzone,
    HNFR_table = as.character(HNFR_table),
    age_class  = as.character(age_class),
    observed   = prop                                      # already in %
  ) |>
  inner_join(est, by = c("HNFR_table", "age_class", "subzone")) |>
  mutate(
    age_class = factor(age_class, levels = age_levels),
    deviation = observed - median,                         # percentage points
    z_score   = if_else(stdev > 0, (observed - median) / stdev, NA_real_),
    likelihood = case_when(
      age_class == "Young"              ~ pnorm(z_score),       # increase
      age_class %in% c("Mature", "Old") ~ 1 - pnorm(z_score),   # loss
      TRUE                              ~ NA_real_
    ),
    rating = cut(likelihood, breaks = lik_breaks, labels = lik_labels,
                 include.lowest = TRUE)
  ) |>
  arrange(HNFR_table, subzone, age_class)

# Check: subzones in the VRI summary with no expected values
#anti_join(distinct(zone_props, subzone, HNFR_table), est,
#          by = c("subzone", "HNFR_table"))


write.csv(comparison, fs::path(dataOutDir, "bumo50k_subzone_approach1_current_comparison.csv"), row.names = FALSE)
          

# ---- Ratings on habitat change ---------------------------------------------------
mo_combine <- "max"   # "max" = higher of Mature/Old loss likelihood (precautionary); "mean" = average

rate3 <- function(p) {
  cut(p, breaks = c(0, 0.33, 0.66, 1),
      labels = c("Low", "Moderate", "High"), include.lowest = TRUE)
}

hazard_levels <- c("Very Low", "Low", "Moderate", "High", "Very High")

# Table 7: Habitat Change Hazard matrix (Province of B.C. 2020, Table 3)
hazard_matrix <- tribble(
  ~early_rating, ~mo_rating,  ~habitat_change_hazard,
  "Low",         "Low",       "Very Low",
  "Low",         "Moderate",  "Low",
  "Low",         "High",      "Moderate",
  "Moderate",    "Low",       "Low",
  "Moderate",    "Moderate",  "Moderate",
  "Moderate",    "High",      "High",
  "High",        "Low",       "Moderate",
  "High",        "Moderate",  "High",
  "High",        "High",      "Very High"
)

habitat_hazard <- comparison |>
  filter(age_class %in% c("Young", "Mature", "Old")) |>
  select(subzone, HNFR_table, age_class, likelihood) |>
  mutate(age_class = as.character(age_class)) |>
  pivot_wider(names_from = age_class, values_from = likelihood, names_prefix = "lik_") |>
  mutate(
    # 1) Early Seral Forest Increase
    early_lik    = lik_Young,
    early_rating = as.character(rate3(early_lik)),
    # 2) Mature and Old Forest Loss
    mo_lik       = if (mo_combine == "max") pmax(lik_Mature, lik_Old, na.rm = TRUE)
    else rowMeans(cbind(lik_Mature, lik_Old), na.rm = TRUE),
    mo_rating    = as.character(rate3(mo_lik)),
    # 3) Old Forest Loss (five-class, Table 6)
    old_lik      = lik_Old,
    old_rating   = cut(old_lik, breaks = lik_breaks, labels = lik_labels,
                       include.lowest = TRUE)
  ) |>
  left_join(hazard_matrix, by = c("early_rating", "mo_rating")) |>
  mutate(
    early_rating          = factor(early_rating, levels = c("Low", "Moderate", "High")),
    mo_rating             = factor(mo_rating,    levels = c("Low", "Moderate", "High")),
    habitat_change_hazard = factor(habitat_change_hazard, levels = hazard_levels)
  ) |>
  select(HNFR_table, subzone,
         early_lik, early_rating,
         mo_lik, mo_rating,
         old_lik, old_rating,
         habitat_change_hazard) |>
  arrange(HNFR_table, subzone)

habitat_hazard

# Count of subzones in each hazard class by HNFR
habitat_hazard |>
  count(HNFR_table, habitat_change_hazard) |>
  pivot_wider(names_from = habitat_change_hazard, values_from = n, values_fill = 0)



###################################################################################3
# Generate a few plots to show the difference. 

library(tidyr)
library(purrr)
library(scales)

age_levels  <- c("Young", "Mid", "Mature", "Old")
hnfr_lab    <- function(x) paste("HNFR", x)

status_levels <- c("Below historic range", "Within historic range", "Above historic range")
status_cols   <- c("Below historic range"  = "#2166AC",
                   "Within historic range" = "#1B7837",
                   "Above historic range"  = "#B2182B")

theme_seral <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor    = element_blank(),
    strip.text          = element_text(face = "bold"),
    plot.title          = element_text(face = "bold"),
    plot.title.position = "plot",
    legend.position     = "top"
  )

hist_caption <- "Grey bar = historic range (lower to upper); white point = historic median; diamond = current VRI 2025"

# ---- Data: subzone level ---------------------------------------------------------
# lower / upper are the actual lower and upper historic proportions
vri_hist <- comparison |>
  mutate(
    status = case_when(
      observed < lower ~ "Below historic range",
      observed > upper ~ "Above historic range",
      TRUE             ~ "Within historic range"
    ),
    status  = factor(status, levels = status_levels),
    subzone = factor(subzone, levels = rev(sort(unique(subzone))))
  )

# ---- Data: HNFR level (weighted by current VRI area of each subzone) ------------------
subzone_vri_area <- zone_props |>
  mutate(HNFR_table = as.character(HNFR_table)) |>
  group_by(HNFR_table, subzone) |>
  summarise(area_ha = sum(zone_sum), .groups = "drop")

vri_hist_hnfr <- comparison |>
  inner_join(subzone_vri_area, by = c("HNFR_table", "subzone")) |>
  group_by(HNFR_table, age_class) |>
  summarise(
    observed = weighted.mean(observed, w = area_ha, na.rm = TRUE),
    lower    = weighted.mean(lower,    w = area_ha, na.rm = TRUE),
    median   = weighted.mean(median,   w = area_ha, na.rm = TRUE),
    upper    = weighted.mean(upper,    w = area_ha, na.rm = TRUE),
    .groups  = "drop"
  ) |>
  mutate(
    status = case_when(
      observed < lower ~ "Below historic range",
      observed > upper ~ "Above historic range",
      TRUE             ~ "Within historic range"
    ),
    status = factor(status, levels = status_levels)
  )

# ---- Plot 2: subzones, one column per age class ------------------------------------
p_hist_subzone <- ggplot(vri_hist, aes(y = subzone)) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 4, colour = "grey82") +
  geom_point(aes(x = median), shape = 21, size = 2.2, fill = "white",
             colour = "grey30", stroke = 0.8) +
  geom_point(aes(x = observed, fill = status), shape = 23, size = 3,
             colour = "black", stroke = 0.5) +
  facet_grid(HNFR_table ~ age_class, scales = "free", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = label_percent(scale = 1)) +
  expand_limits(x = 0) +
  labs(
    title    = "Current age-class amounts compared with historic levels, by subzone",
    subtitle = hist_caption,
    x = "Proportion of subzone forest area", y = NULL
  ) +
  theme_seral +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y       = element_text(angle = 0),
    panel.spacing      = unit(0.7, "lines")
  )

# ---- Plot 3: one small panel per subzone ------------------------------------------
p_hist_panels <- vri_hist |>
  mutate(panel = paste0(subzone, " (", HNFR_table, ")"),
         panel = factor(panel, levels = sort(unique(panel)))) |>
  ggplot(aes(x = age_class)) +
  geom_col(aes(y = observed, fill = status), width = 0.65, alpha = 0.85) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, linewidth = 0.6) +
  geom_point(aes(y = median), shape = 21, size = 2, fill = "white", stroke = 0.7) +
  facet_wrap(~ panel, ncol = 5) +
  scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 100)) +
  labs(
    title    = "Current vs historic age-class distribution by subzone",
    subtitle = "Bar = current VRI 2025; whiskers = historic range (lower to upper); white point = historic median",
    x = NULL, y = "Proportion of subzone forest area"
  ) +
  theme_seral +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(size = 8))





###################################################################################
## Current VRI proportions vs historic (approach 1) median and lower / upper limits,
## and summaries by habitat change hazard rating
## Run after `comparison`, `zone_props`, `habitat_hazard` and `hazard_matrix` are created
###################################################################################

library(tidyr)
library(purrr)
library(scales)
library(ggrepel)   # install.packages("ggrepel") if needed

age_levels    <- c("Young", "Mid", "Mature", "Old")
hnfr_lab      <- function(x) paste("HNFR", x)
hazard_levels <- c("Very Low", "Low", "Moderate", "High", "Very High")
hazard_cols   <- c("Very Low" = "#1A9850", "Low" = "#91CF60", "Moderate" = "#FEE08B",
                   "High" = "#FC8D59", "Very High" = "#D73027")

status_levels <- c("Below historic range", "Within historic range", "Above historic range")
status_cols   <- c("Below historic range"  = "#2166AC",
                   "Within historic range" = "#1B7837",
                   "Above historic range"  = "#B2182B")

theme_seral <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor    = element_blank(),
    strip.text          = element_text(face = "bold"),
    plot.title          = element_text(face = "bold"),
    plot.title.position = "plot",
    legend.position     = "top"
  )

hist_caption <- "Grey bar = historic range (lower to upper); white point = historic median; diamond = current VRI 2025"

# ---- Data: subzone level ---------------------------------------------------------
# lower / upper are the actual lower and upper historic proportions
vri_hist <- comparison |>
  mutate(
    status = case_when(
      observed < lower ~ "Below historic range",
      observed > upper ~ "Above historic range",
      TRUE             ~ "Within historic range"
    ),
    status  = factor(status, levels = status_levels),
    subzone = factor(subzone, levels = rev(sort(unique(subzone))))
  )

# ---- Data: HNFR level (weighted by current VRI area of each subzone) ------------------
subzone_vri_area <- zone_props |>
  mutate(HNFR_table = as.character(HNFR_table)) |>
  group_by(HNFR_table, subzone) |>
  summarise(area_ha = sum(zone_sum), .groups = "drop")

vri_hist_hnfr <- comparison |>
  inner_join(subzone_vri_area, by = c("HNFR_table", "subzone")) |>
  group_by(HNFR_table, age_class) |>
  summarise(
    observed = weighted.mean(observed, w = area_ha, na.rm = TRUE),
    lower    = weighted.mean(lower,    w = area_ha, na.rm = TRUE),
    median   = weighted.mean(median,   w = area_ha, na.rm = TRUE),
    upper    = weighted.mean(upper,    w = area_ha, na.rm = TRUE),
    .groups  = "drop"
  ) |>
  mutate(
    status = case_when(
      observed < lower ~ "Below historic range",
      observed > upper ~ "Above historic range",
      TRUE             ~ "Within historic range"
    ),
    status = factor(status, levels = status_levels)
  )

# ---- Plot 1: HNFR summary --------------------------------------------------------
p_hist_hnfr <- ggplot(vri_hist_hnfr, aes(x = age_class)) +
  geom_linerange(aes(ymin = lower, ymax = upper), linewidth = 7, colour = "grey82") +
  geom_point(aes(y = median), shape = 21, size = 3, fill = "white",
             colour = "grey30", stroke = 0.9) +
  geom_point(aes(y = observed, fill = status), shape = 23, size = 3.8,
             colour = "black", stroke = 0.6) +
  geom_text(aes(y = observed, label = paste0(round(observed), "%")),
            nudge_x = 0.3, size = 3, hjust = 0) +
  facet_wrap(~ HNFR_table, nrow = 2, labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
  scale_x_discrete(expand = expansion(add = c(0.6, 0.9))) +   # room for labels
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 100)) +
  labs(
    title    = "Current age-class amounts compared with historic levels, by HNFR",
    subtitle = paste("Area-weighted by subzone.", hist_caption),
    x = NULL, y = "Proportion of HNFR forest area"
  ) +
  theme_seral +
  theme(panel.grid.major.x = element_blank())

# ---- Plot 2: subzones, one column per age class ------------------------------------
p_hist_subzone <- ggplot(vri_hist, aes(y = subzone)) +
  geom_linerange(aes(xmin = lower, xmax = upper), linewidth = 4, colour = "grey82") +
  geom_point(aes(x = median), shape = 21, size = 2.2, fill = "white",
             colour = "grey30", stroke = 0.8) +
  geom_point(aes(x = observed, fill = status), shape = 23, size = 3,
             colour = "black", stroke = 0.5) +
  facet_grid(HNFR_table ~ age_class, scales = "free", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
  scale_x_continuous(labels = label_percent(scale = 1)) +
  expand_limits(x = 0) +
  labs(
    title    = "Current age-class amounts compared with historic levels, by subzone",
    subtitle = hist_caption,
    x = "Proportion of subzone forest area", y = NULL
  ) +
  theme_seral +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y       = element_text(angle = 0),
    panel.spacing      = unit(0.7, "lines")
  )

# ---- Plot 3: one small panel per subzone, ordered by hazard rating -------------------
panel_order <- habitat_hazard |>
  mutate(subzone = as.character(subzone),
         panel   = paste0(subzone, " (", HNFR_table, ")\n",
                          coalesce(as.character(habitat_change_hazard), "Not rated"), " hazard")) |>
  arrange(desc(habitat_change_hazard), HNFR_table, subzone) |>
  select(subzone, HNFR_table, panel)

p_hist_panels <- vri_hist |>
  mutate(subzone = as.character(subzone)) |>
  left_join(panel_order, by = c("subzone", "HNFR_table")) |>
  mutate(panel = coalesce(panel, paste0(subzone, " (", HNFR_table, ")\nNot rated")),
         panel = factor(panel, levels = unique(c(panel_order$panel, sort(unique(panel)))))) |>
  ggplot(aes(x = age_class)) +
  geom_col(aes(y = observed, fill = status), width = 0.65, alpha = 0.85) +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.3, linewidth = 0.6) +
  geom_point(aes(y = median), shape = 21, size = 2, fill = "white", stroke = 0.7) +
  facet_wrap(~ panel, ncol = 5) +
  scale_fill_manual(values = status_cols, name = NULL, drop = FALSE) +
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 100)) +
  labs(
    title    = "Current vs historic age-class distribution by subzone",
    subtitle = "Ordered by habitat change hazard. Bar = current VRI 2025; whiskers = historic range (lower to upper); white point = historic median",
    x = NULL, y = "Proportion of subzone forest area"
  ) +
  theme_seral +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(size = 8))

# ===================================================================================
# Plots by habitat change hazard rating
# ===================================================================================

hazard_data <- habitat_hazard |>
  mutate(subzone = as.character(subzone)) |>
  left_join(subzone_vri_area, by = c("HNFR_table", "subzone"))

# ---- Plot 4: forest area in each hazard class, by HNFR ---------------------------
hazard_area <- hazard_data |>
  filter(!is.na(habitat_change_hazard)) |>
  group_by(HNFR_table, habitat_change_hazard) |>
  summarise(area_ha = sum(area_ha, na.rm = TRUE), .groups = "drop") |>
  group_by(HNFR_table) |>
  mutate(pct = area_ha / sum(area_ha) * 100) |>
  ungroup()

p_hazard_area <- ggplot(hazard_area,
                        aes(x = pct, y = factor(HNFR_table, levels = rev(sort(unique(HNFR_table)))),
                            fill = habitat_change_hazard)) +
  geom_col(width = 0.7, position = position_stack(reverse = TRUE), colour = "white") +
  geom_text(aes(label = if_else(pct >= 8, paste0(comma(area_ha, accuracy = 1), " ha"), "")),
            position = position_stack(vjust = 0.5, reverse = TRUE), size = 2.8) +
  scale_fill_manual(values = hazard_cols, name = "Habitat change hazard", drop = FALSE) +
  scale_y_discrete(labels = hnfr_lab) +
  scale_x_continuous(labels = label_percent(scale = 1), expand = c(0, 0)) +
  labs(
    title    = "Forest area by habitat change hazard rating",
    subtitle = "Share of each HNFR's current forest area (VRI 2025) in each hazard class",
    x = "Proportion of HNFR forest area", y = NULL
  ) +
  theme_seral +
  theme(panel.grid.major.y = element_blank())


# ---- Plot 6: all ratings by subzone -------------------------------------------------
p_hazard_tiles <- hazard_data |>
  transmute(
    HNFR_table,
    subzone = factor(subzone, levels = rev(sort(unique(subzone)))),
    `Early seral increase`  = as.character(early_rating),
    `Mature + old loss`     = as.character(mo_rating),
    `Old forest loss`       = as.character(old_rating),
    `Habitat change hazard` = as.character(habitat_change_hazard)
  ) |>
  pivot_longer(-c(HNFR_table, subzone), names_to = "indicator", values_to = "rating") |>
  mutate(
    indicator = factor(indicator, levels = c("Early seral increase", "Mature + old loss",
                                             "Old forest loss", "Habitat change hazard")),
    rating    = factor(rating, levels = hazard_levels)
  ) |>
  ggplot(aes(x = indicator, y = subzone, fill = rating)) +
  geom_tile(colour = "white", linewidth = 0.8) +
  geom_text(aes(label = rating), size = 2.8) +
  facet_grid(HNFR_table ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = hazard_cols, na.value = "grey90", guide = "none") +
  scale_x_discrete(position = "top") +
  labs(
    title    = "Indicator and hazard ratings by subzone",
    subtitle = "Following the B.C. Forest Biodiversity Protocol (2020), Tables 1 and 3",
    x = NULL, y = NULL
  ) +
  theme_seral +
  theme(panel.grid = element_blank(), strip.text.y = element_text(angle = 0))

# # ---- Show and save --------------------------------------------------------
# hist_plots <- list(
#   vri_vs_historic_hnfr    = list(plot = p_hist_hnfr,    width = 10, height = 7),
#   vri_vs_historic_subzone = list(plot = p_hist_subzone, width = 12, height = 10),
#   vri_vs_historic_panels  = list(plot = p_hist_panels,  width = 13, height = 12),
#   hazard_area_hnfr        = list(plot = p_hazard_area,  width = 10, height = 5),
#  # hazard_likelihood_matrix = list(plot = p_hazard_lik,  width = 10, height = 8),
#   hazard_ratings_subzone  = list(plot = p_hazard_tiles, width = 9,  height = 10)
# )
# 
# walk(hist_plots, ~ print(.x$plot))
# 
# iwalk(hist_plots, ~ ggsave(
#   filename = fs::path(OutDir, paste0(.y, ".png")),
#   plot     = .x$plot,
#   width    = .x$width,
#   height   = .x$height,
#   dpi      = 300,
#   bg       = "white"
# ))


## Generate a plot for the 2025 map showing hazards: 

### NOT YET TESTED. 
###################################################################################
## Map the habitat change hazard ratings
## Run after `comparison` and `habitat_hazard` are created
##
## Joins the ratings to the BEC / HNFR forest mask polygons by HNFR and subzone,
## writes a GeoPackage, and draws maps of each rating.
###################################################################################

library(sf)
library(dplyr)
library(tidyr)
library(ggplot2)

hazard_levels <- c("Very Low", "Low", "Moderate", "High", "Very High")
hazard_cols   <- c("Very Low" = "#1A9850", "Low" = "#91CF60", "Moderate" = "#FEE08B",
                   "High" = "#FC8D59", "Very High" = "#D73027", "Not rated" = "grey85")

# Rating as a factor, with unrated areas shown as "Not rated" (maps only)
as_rating <- function(x) {
  x <- as.character(x)
  factor(if_else(is.na(x), "Not rated", x), levels = c(hazard_levels, "Not rated"))
}

# ---- 1. Polygons: BEC / HNFR forest mask, dissolved to HNFR x subzone ----------------
becfr <- st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask.gpkg"))

bec_subzone <- becfr |>
  filter(matched == TRUE) |>
  mutate(
    subzone    = sub("[0-9].*$", "", MAP_LABEL),
    HNFR_table = as.character(HNFR_table)
  ) |>
  st_make_valid() |>
  group_by(HNFR_table, subzone) |>
  summarise(.groups = "drop") |>                         # dissolve to one feature each
  st_make_valid() |>
  mutate(area_ha = round(as.numeric(st_area(geom)) / 10000, 1))

# ---- 2. Attributes: ratings + current vs historic amounts for each age class ------------
ratings <- habitat_hazard |>
  mutate(
    subzone    = as.character(subzone),
    HNFR_table = as.character(HNFR_table),
    across(c(early_rating, mo_rating, old_rating, habitat_change_hazard), as.character),
    across(c(early_lik, mo_lik, old_lik), ~ round(.x * 100, 1))   # likelihood as %
  )

age_values <- comparison |>
  mutate(subzone = as.character(subzone), HNFR_table = as.character(HNFR_table)) |>
  select(HNFR_table, subzone, age_class, observed, median, deviation, z_score) |>
  mutate(across(c(observed, median, deviation, z_score), ~ round(.x, 2))) |>
  pivot_wider(names_from = age_class,
              values_from = c(observed, median, deviation, z_score),
              names_glue = "{age_class}_{.value}")                 # e.g. Young_observed

hazard_sf <- bec_subzone |>
  left_join(ratings,    by = c("HNFR_table", "subzone")) |>
  left_join(age_values, by = c("HNFR_table", "subzone")) |>
  mutate(habitat_change_hazard = factor(habitat_change_hazard, levels = hazard_levels))

# Check: subzones on the map with no rating (e.g. not calculated, or HNFR mismatch)
hazard_sf |>
  st_drop_geometry() |>
  filter(is.na(habitat_change_hazard)) |>
  select(HNFR_table, subzone, area_ha)

# ---- 3. Write the spatial output ----------------------------------------------------
st_write(hazard_sf, fs::path(spatialOutDir, "bumo_habitat_change_hazard.gpkg"),
         layer = "hazard_subzone", append = FALSE)

# ---- 4. Maps ----------------------------------------------------------------------
# Simplified copy for plotting only (faster to draw; the gpkg keeps full detail)
hazard_plot <- st_simplify(hazard_sf, preserveTopology = TRUE, dTolerance = 100) |>
  mutate(hazard_map = as_rating(habitat_change_hazard))

# Map 1: Habitat Change Hazard
p_map_hazard <- ggplot(hazard_plot) +
  geom_sf(aes(fill = hazard_map), colour = "grey40", linewidth = 0.1) +
  geom_sf(data = aoi, fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_manual(values = hazard_cols, drop = FALSE, name = "Habitat change\nhazard") +
  labs(
    title    = "Habitat change hazard by BEC subzone",
    subtitle = "B.C. Forest Biodiversity Protocol (2020); current conditions from VRI 2025"
  ) +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"), legend.position = "right")

# Map 2: all four ratings side by side
ratings_long <- hazard_plot |>
  select(HNFR_table, subzone, early_rating, mo_rating, old_rating, habitat_change_hazard) |>
  mutate(habitat_change_hazard = as.character(habitat_change_hazard)) |>
  pivot_longer(c(early_rating, mo_rating, old_rating, habitat_change_hazard),
               names_to = "indicator", values_to = "rating") |>
  mutate(
    indicator = factor(indicator,
                       levels = c("early_rating", "mo_rating", "old_rating", "habitat_change_hazard"),
                       labels = c("Early seral increase", "Mature + old loss",
                                  "Old forest loss", "Habitat change hazard")),
    rating = as_rating(rating)
  )

p_map_ratings <- ggplot(ratings_long) +
  geom_sf(aes(fill = rating), colour = NA) +
  geom_sf(data = aoi, fill = NA, colour = "black", linewidth = 0.3) +
  facet_wrap(~ indicator, nrow = 2) +
  scale_fill_manual(values = hazard_cols, drop = FALSE, name = "Rating") +
  labs(title = "Indicator and hazard ratings by BEC subzone") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"),
        strip.text = element_text(face = "bold"),
        legend.position = "right")

# Map 3: departure of Young forest from the historic median (percentage points)
p_map_young <- ggplot(hazard_plot) +
  geom_sf(aes(fill = Young_deviation), colour = "grey40", linewidth = 0.1) +
  geom_sf(data = aoi, fill = NA, colour = "black", linewidth = 0.4) +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                       na.value = "grey85", name = "Young forest:\ncurrent - historic\n(% points)") +
  labs(title = "Departure of current young forest from the historic median") +
  theme_void(base_size = 11) +
  theme(plot.title = element_text(face = "bold"))

p_map_hazard
p_map_ratings
p_map_young

ggsave(fs::path(OutDir, "map_habitat_change_hazard.png"), p_map_hazard,
       width = 9, height = 9, dpi = 300, bg = "white")
ggsave(fs::path(OutDir, "map_hazard_indicator_ratings.png"), p_map_ratings,
       width = 12, height = 11, dpi = 300, bg = "white")
ggsave(fs::path(OutDir, "map_young_forest_departure.png"), p_map_young,
       width = 9, height = 9, dpi = 300, bg = "white")

