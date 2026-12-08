#02:_approach_1

# estimate the fire cycles from published estimates. 
# convert the long term fire cycles to expected seral amounts based on survivorship model 
# estimate range of confidence


# sensitivity analysis with varying value of c 


# set up libraries
library(sf)
library(terra)
library(dplyr)
library(ggplot2)
library(tidyr)
library(stringr)
library(purrr)
library(scales)


# set up data folders # note these are shared with other github repos for BuMo project 
DataDir <- '../BuMo_data_prep/data'

spatialDir <- fs::path(DataDir,'spatial')

OutDir <- '../BuMo_data_prep/out'
dataOutDir <- file.path(OutDir,'data')
spatialOutDir <- file.path(OutDir,'spatial')

# read in the prepared file 
becfr <-st_read(fs::path(spatialOutDir, "BEC_hnfr_BuMo_forest_mask.gpkg"))

# # # check the size of the false bec units 
# aa <- becfr |>
#   st_drop_geometry() |>
#   dplyr::select("matched", "area_Ha")
# 
# max_area <- 100  # only show polygons up to 50 ha
# # 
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
# this includes excluding areas where unmatched BEC zones (ie small areas removed by threshold filter)

bdf <- becfr |> 
  st_drop_geometry() |> 
  filter(matched == TRUE) |> 
  mutate(subzone = sub("[0-9].*$", "", MAP_LABEL)) |> 
  group_by(HNFR,subzone, HNFR_table) |> 
  summarise(becfr_area_ha = sum(area_Ha)) 
  
bdf <- bdf |> 
  group_by(HNFR) |> 
  mutate(hnfr_total_ha = sum(becfr_area_ha)) |> 
  ungroup() |> 
  rowwise() |> 
  mutate(becfr_percent_hnfr = round((becfr_area_ha/hnfr_total_ha)*100,1)) |>
  select(-HNFR_table)
 
# Table contains 
# HNFR  - fire regime
# Subzone - bec zone
# becfr_area_ha - area of the bec zone 
# hnfr_total_ha - total area of HNFR group 
# becfr_percent_hnfr - the percent the bec zone contributes to HNFR total  

write.csv(bdf, fs::path(dataOutDir, "bumo50k_forest_bec_hnfr_area_pc.csv"))


############################################################################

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


########################################################################
## create a central table to use for age class key range per Map label / subzone

bec_key <- tribble(
  ~MAP_LABEL, ~HNFR_table, ~Young,           ~Mid,     ~Mature,   ~Old,  ~NDT, ~Notes,                                       
  "SBPSmc",   "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSdk",    "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSdw3",   "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSdw2",   "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBPSxc",   "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBPSdc",   "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "MSxv",     "4a",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSmc2",   "4b",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSmc3",   "4b",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBPSmk",   "4b",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSmk1",   "4b",  "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "ICHmc1",   "6a",  "<40",            "40-100", "100-250", ">250", "NDT2", NA,                                            
  "ICHmc2",   "6a",  "<40",            "40-100", "100-250", ">250", "NDT2", NA,                                            
  "ESSFmc",   "6b",  "<40",            "40-120", "120-250", ">250", "NDT2", NA,                                            
  "ESSFmcw",  "6b",  "<40",            "40-120", "120-250", ">250", "NDT2", "converted to ESSFmc value and updated NDT",   
  "ESSFxv1",  "6b",  "<40",            "40-120", "120-250", ">250", NA,     NA,                                            
  "ESSFxvp",  "6b",  "Not calculated", NA,       NA,        NA,     "NDT5", "updated to Not calculated",          
  "ESSFmv1",  "7",   "<40",            "40-120", "120-250", ">250", "NDT2", NA,                                            
  "ESSFmv3",  "7",   "<40",            "40-120", "120-250", ">250", "NDT2", NA,                                            
  "SBSwk3",   "7",   "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "SBSwk3a",  "7",   "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "BWBSdk",   "7",   "<40",            "40-100", "100-140", ">140", "NDT3", NA,                                            
  "CWHds2",   "6b",  "<40",            "40-100", "100-140", ">140", "NDT2", NA,                                            
  "ESSFmk",   "8",   "<40",            "40-120", "120-250", ">250", "NDT2", NA,                                            
  "ESSFmkw",  "8",   "<40",            "40-120", "120-250", ">250", "NDT2", "updated to ESSF mk values",                   
  "ESSFwv",   "8",   "<40",            "40-120", "120-250", ">250", "NDT1", NA,                                            
  "ESSFwvw",  "8",   "<40",            "40-120", "120-250", ">250", NA,     NA,                                            
  "ESSFmw",   "8",   "<40",            "40-120", "120-250", ">250", "NDT2", NA,                                            
  "CWHws1",   "8",   "<40",            "40-80",  "80-250",  ">250", "NDT2", NA,                                            
  "CWHws2",   "8",   "<40",            "40-80",  "80-250",  ">250", "NDT2", NA,                                            
  "MHmm1",    "8",   "<40",            "40-80",  "80-250",  ">250", "NDT1", "differs from biodiversity guidebook",         
  "MHmm2",    "8",   "<40",            "40-80",  "80-250",  ">250", "NDT1", "differs from biodiversity guidebook",         
  "CWHms2",   "8",   "<40",            "40-80",  "80-250",  ">250", "NDT2", NA,                                            
  "CWHvm1",   "8",   "<40",            "40-80",  "80-250",  ">250", "NDT1", NA,                                            
  "CWHvm2",   "8",   "<40",            "40-80",  "80-250",  ">250", "NDT1", NA,                                            
  "MHmmp",    "8",   "Not calculated", NA,       NA,        NA,     "NDT5", NA,                                            
  "BAFAun",   "8",   "Not calculated", NA,       NA,        NA,     NA,     NA,                                            
  "BAFAunp",  "8",   "Not calculated", NA,       NA,        NA,     NA,     NA,                                            
  "CMAun",    "8",   "Not calculated", NA,       NA,        NA,     NA,     NA,                                            
  "CMAunp",   "8",   "Not calculated", NA,       NA,        NA,     NA,     NA,                                           
  "ESSFmcp",  "8",   "Not calculated", NA,       NA,        NA,     "NDT5", NA,                                            
  "ESSFmkp",  "8",   "Not calculated", NA,       NA,        NA,     "NDT5", NA,                                            
  "ESSFmvp",  "8",   "Not calculated", NA,       NA,        NA,     "NDT5", NA,                                           
  "ESSFwvp",  "8",   "Not calculated", NA,       NA,        NA,     "NDT5", NA                                        
)

fire_regime_bec <- bec_key |>
  mutate(subzone = sub("[0-9].*$", "", MAP_LABEL)) |> 
  mutate(
    early_mid  = as.numeric(str_extract(Young, "\\d+")),   # "<40"     -> 40
    mid_mature = as.numeric(str_extract(Mid,   "\\d+$")),  # "40-100"  -> 100
    mature_old = as.numeric(str_extract(Old,   "\\d+"))  # ">140"    -> 140
  ) |>
  select(-Notes)

# # check all subzones have equal age groupings # looking for n_seq = 1
# age_check <- fire_regime_bec |>
#   group_by(subzone) |>
#   summarise(
#     n_labels    = n(),
#     n_sequences = n_distinct(early_mid, mid_mature, mature_old),
#     labels      = paste(MAP_LABEL, collapse = ", "),
#     .groups = "drop"
#   
write.csv(fire_regime_bec, fs::path(dataOutDir, "bumo50k_bec_age_class.csv"))


############################################################################
# Set up table with the values to test, this can also be input from a table 

fire_interval_key <- tribble(
  ~MAP_LABEL, ~HNFR_table, ~fr_bumo_min, ~fr_bumo_max, ~fr_stev, ~fr_daust_min, ~fr_daust_max, ~fr_prov_guide,
  "SBPSmc",   "4a",        35,           70,           91,       NA,            NA,            100,
  "SBSdk",    "4a",        35,           70,           92,       63,            307,           125,
  "SBSdw3",   "4a",        35,           70,           NA,       NA,            NA,            125,
  "SBSdw2",   "4a",        35,           70,           NA,       NA,            NA,            125,  
  "SBPSxc",   "4a",        35,           70,           NA,       NA,            NA,            100,  
  "SBPSdc",   "4a",        35,           70,           NA,       NA,            NA,            100,  
  "MSxv",     "4a",        35,           70,           NA,       NA,            NA,            150,  
  "SBSmc2",   "4b",        70,           120,          124,      105,           596,           125,
  "SBPSmk",   "4b",        70,           120,          NA,       NA,            NA,            100,  
  "SBSmk1",   "4b",        70,           120,          NA,       NA,            NA,            125,  
  "ICHmc1",   "6a",        120,          NA,           NA,       NA,            NA,            200,
  "ICHmc2",   "6a",        120,          NA,           NA,       NA,            NA,            200,
  "ESSFmc",   "6b",        120,          250,          166,      NA,            NA,            200,
  "ESSFmcw",  "6b",        120,          250,          NA,       NA,            NA,            NA,
  "ESSFxv1",  "6b",        120,          250,          NA,       NA,            NA,            200,  
  "ESSFxvp",  "6b",        120,          250,          NA,       NA,            NA,            NA,   
  "BWBSdk",   "7",         250,          500,          NA,       NA,            NA,            100, 
  "ESSFmv1",  "7",         250,          500,          NA,       NA,            NA,            200,
  "ESSFmv3",  "7",         250,          500,          NA,       NA,            NA,            200,
  "SBSwk3",   "7",         250,          500,          NA,       114,           613,           125,
  "SBSwk3a",  "7",         250,          500,          NA,       114,           613,           125,  
  "CWHds2",   "6b",         250,          500,          NA,       NA,            NA,            200,  
  "MHmm1",    "8",         500,          NA,           NA,       NA,            NA,            350,  
  "MHmm2",    "8",         500,          NA,           NA,       NA,            NA,            350,
  "MHmmp",    "8",         500,          NA,           NA,       NA,            NA,            NA,
  "CWHms2",   "8",         500,          NA,           NA,       NA,            NA,            200,  
  "CWHws1",   "8",         500,          NA,           NA,       NA,            NA,            200,
  "CWHws2",   "8",         500,          NA,           NA,       NA,            NA,            200,
  "CWHvm1",   "8",         500,          NA,           NA,       NA,            NA,            250,  
  "CWHvm2",   "8",         500,          NA,           NA,       NA,            NA,            250,  
  "ESSFmk",   "8",         500,          NA,           237,      NA,            NA,            200,
  "ESSFwv",   "8",         500,          NA,           220,      NA,            NA,            350,
  "ESSFmkw",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFwvw",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmw",   "8",         500,          NA,           NA,       NA,            NA,            200,  
  "BAFAun",   "8",         500,          NA,           NA,       NA,            NA,            NA,
  "BAFAunp",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "CMAun",    "8",         500,          NA,           NA,       NA,            NA,            NA,
  "CMAunp",   "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmcp",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmkp",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFmvp",  "8",         500,          NA,           NA,       NA,            NA,            NA,
  "ESSFwvp",  "8",         500,          NA,           NA,       NA,            NA,            NA
) |> 
  mutate(subzone = sub("[0-9].*$", "", MAP_LABEL)) 

head(fire_interval_key)
head(fire_regime_bec)

# Run BuMo estimates 
fire_run <- fire_interval_key |> 
  group_by(subzone) |> 
  mutate(lci = fr_bumo_min, 
         upi = fr_bumo_max) |> 
  rowwise() |> 
  mutate(fmedian = median(c(fr_bumo_min,fr_bumo_max), na.rm = T))|> 
 select(subzone, lci,upi,fmedian) 

# add estimates for SE if missing using formular in Andison 
# applied the formular  = dif <- -2.56 + 0.1834 * median value, # with upper and lower 
# confidence intervals = median plus or minus dif value. 

fire_run <- fire_run |> 
  rowwise() |> 
  mutate(dif = ifelse(is.na(upi), (-2.56 + 0.1834 * lci), NA)) |> 
  mutate(flci = ifelse(is.na(dif), lci, fmedian - dif),
         fuci = ifelse(is.na(dif), upi, fmedian + dif)) |> 
  select(-"lci", -"upi", -"dif" )



#############################
# convert to format for running function
fire_run_long <- fire_run |>
   pivot_longer(
     cols      = -subzone,
     names_to  = "type",
     values_to = "time"
   )


# 3. Join to the zones, add the c values, and run the function
results <- fire_regime_bec |>
  filter(!is.na(early_mid)) |>
  select(subzone, HNFR_table, early_mid, mid_mature, mature_old) |>
  inner_join(fire_run_long, by = "subzone", relationship = "many-to-many") |>
  mutate(
    c = 1.0,
    age_class_props(early_mid, mid_mature, mature_old, time, c)
  ) 


# ---- Safe high / low limits per subzone and age class ----------------------
# Extends each confidence bound outward by 1.5 x its distance from the median:
#   safe_max = upper + k * (upper - median)
#   safe_min = lower - k * (median - lower)
# e.g. median = 19, upper = 25 -> safe_max = 25 + 1.5 * (25 - 19) = 34
# TODO: note not sure how to deal with with the max and min where values are reversed?
# using max for the time being but might want to check? 

k <- 1.5

safe_limits <- results |>
  distinct() |>
  pivot_longer(all_of(age_levels), names_to = "age_class", values_to = "prop") |>
  mutate(age_class = factor(age_class, levels = age_levels)) |>
  select(subzone, HNFR_table, age_class, type, prop) |>
  pivot_wider(names_from = type, values_from = prop, values_fn = mean) |>
  mutate(
    # flci/fuci are fire-cycle bounds, so for some classes (e.g. Young)
    # flci gives the HIGHER proportion. Take the actual upper/lower value.
    upper    = pmax(flci, fuci),
    lower    = pmin(flci, fuci),
    safe_max = pmin(upper + k * (upper - fmedian), 1),   # cap at 100%
    safe_min = pmax(lower - k * (fmedian - lower), 0)    # floor at 0%
  ) |>
  select(subzone, HNFR_table, age_class,
         safe_min, lower, median = fmedian, upper, safe_max) |>
  arrange(HNFR_table, subzone, age_class)

# Percent version for reporting
safe_limits_pc <- safe_limits |>
  mutate(across(safe_min:safe_max, ~ round(.x * 100, 1)))

# estimate the SD based on the safe high - safe low / 2.56
safe_limits_pc <- safe_limits_pc |> 
  mutate(stdev = (upper - lower)/2.56)


write.csv(safe_limits_pc, fs::path(dataOutDir, "bumo50k_subzone_approach1_estimates.csv"), row.names = FALSE)



#####################################################################
## Summarise of findings based on 1.0 c value
#####################################################################

subzone_area <- bdf |>
  ungroup() |>                               
  select(
    subzone    = subzone,
    HNFR_table = HNFR,
    area_ha    = becfr_area_ha
  ) |>
  mutate(area_ha = as.numeric(area_ha)) |>
  group_by(subzone, HNFR_table) |>
  summarise(area_ha = sum(area_ha), .groups = "drop")

# define age levels
age_levels <- c("Young", "Mid", "Mature", "Old")
age_cols   <- c(Young = "#C7E9C0", Mid = "#74C476", Mature = "#238B45", Old = "#00441B")
hnfr_lab   <- function(x) paste("HNFR", x)


# One row per subzone x type x age class
res_long <- results |>
  distinct() |>
  pivot_longer(all_of(age_levels), names_to = "age_class", values_to = "prop") |>
  mutate(age_class = factor(age_class, levels = age_levels))

# Per-subzone lci / median / upi values
res_summary <- res_long |>
  group_by(subzone, HNFR_table, age_class) |>
  summarise(
    lci    = median(prop[type == "flci"]),
    median = median(prop[type == "fmedian"]),
    upi    = median(prop[type == "fuci"]),
    .groups = "drop"
  ) |>
  mutate(subzone = factor(subzone, levels = rev(sort(unique(subzone)))))   # alphabetical, top to bottom

# Area-weighted HNFR summary: weight each subzone by its area within each
# fire-interval scenario, then spread lci / median / upi into columns
hnfr_summary <- res_long |>
  inner_join(subzone_area, by = c("subzone", "HNFR_table")) |>
  group_by(HNFR_table, type, age_class) |>
  summarise(prop = weighted.mean(prop, w = area_ha), .groups = "drop") |>
  pivot_wider(names_from = type, values_from = prop) |>
  rename(median = fmedian)

# ---- Shared theme ---------------------------------------------------------
theme_seral <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold"),
    plot.title       = element_text(face = "bold")
  )

# ---- Plot 1: lci-upi range by subzone, faceted by age class -------------------
p_range <- ggplot(res_summary, aes(x = median, y = subzone, colour = HNFR_table)) +
  geom_linerange(aes(xmin = lci, xmax = upi), linewidth = 3, alpha = 0.35) +
  geom_point(size = 2) +
  facet_grid(HNFR_table ~ age_class, scales = "free_y", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_x_continuous(labels = percent, limits = c(0, NA)) +
  scale_colour_brewer(palette = "Dark2", guide = "none") +
  labs(
    title    = "Predicted proportion of each age class by subzone",
    subtitle = "Point = median fire return interval; bar = lci to upi",
    x = "Proportion of landscape", y = NULL
  ) +
  theme_seral +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y       = element_text(angle = 0),
    panel.spacing      = unit(0.8, "lines")
  )

# ---- Plot 2: stacked median composition by subzone -------------------------
p_stack <- ggplot(res_summary, aes(x = median, y = subzone, fill = age_class)) +
  geom_col(width = 0.75, position = position_stack(reverse = TRUE)) +
  facet_grid(HNFR_table ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = age_cols, name = "Age class") +
  scale_x_continuous(labels = percent, expand = c(0, 0)) +
  labs(
    title    = "Median predicted age-class composition",
    subtitle = "At the median fire return interval",
    x = "Proportion of landscape", y = NULL
  ) +
  theme_seral +
  theme(
    legend.position    = "top",
    panel.grid.major.y = element_blank(),
    strip.text.y       = element_text(angle = 0)
  )

# ---- Plot 3: area-weighted summary by HNFR ---------------------------------
p_hnfr <- ggplot(hnfr_summary, aes(x = age_class, y = median, fill = age_class)) +
  geom_col(width = 0.7) +
  geom_errorbar(aes(ymin = flci, ymax = fuci), width = 0.2, linewidth = 0.6) +
  geom_text(aes(label = percent(median, accuracy = 1), y = pmax(flci, fuci)),
            vjust = -0.6, size = 3) +
  facet_wrap(~ HNFR_table, nrow = 2, labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_fill_manual(values = age_cols, guide = "none") +
  scale_y_continuous(labels = percent, expand = expansion(mult = c(0, 0.12))) +
  labs(
    title    = "Predicted age-class distribution by fire regime (HNFR)",
    subtitle = "Weighted by subzone area. Bar = median; whiskers = lci to upi",
    x = NULL, y = "Proportion of HNFR area"
  ) +
  theme_seral +
  theme(panel.grid.major.x = element_blank())

p_hnfr




# Plots using full max and min extents

# ---- Safe limits plots ----------------------------------------------------
range_caption <- "Point = median; thick bar = lower to upper (fire cycle bounds); thin grey line = safe min to safe max (1.5 x)"

# ---- Plot 1: ranges by subzone, faceted by age class --------------------------
p_safe_subzone <- safe_limits_pc |>
  mutate(subzone = factor(subzone, levels = rev(sort(unique(subzone))))) |>
  ggplot(aes(y = subzone)) +
  geom_linerange(aes(xmin = safe_min, xmax = safe_max),
                 linewidth = 0.9, colour = "grey65", na.rm = TRUE) +
  geom_linerange(aes(xmin = lower, xmax = upper, colour = age_class),
                 linewidth = 3.5, na.rm = TRUE) +
  geom_point(aes(x = median), shape = 21, size = 2.2,
             fill = "white", colour = "black", stroke = 0.8, na.rm = TRUE) +
  facet_grid(HNFR_table ~ age_class, scales = "free", space = "free_y",
             labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_colour_manual(values = age_cols_line, guide = "none") +
  scale_x_continuous(labels = label_percent(scale = 1)) +
  expand_limits(x = 0) +
  labs(
    title    = "Predicted age-class ranges and safe limits by subzone",
    subtitle = range_caption,
    x = "Proportion of subzone", y = NULL
  ) +
  theme_seral +
  theme(
    panel.grid.major.y = element_blank(),
    strip.text.y       = element_text(angle = 0),
    panel.spacing      = unit(0.8, "lines")
  )

# ---- Plot 2: area-weighted ranges by HNFR -------------------------------------
safe_hnfr <- safe_limits_pc |>
  inner_join(subzone_area, by = c("subzone", "HNFR_table")) |>
  group_by(HNFR_table, age_class) |>
  summarise(across(safe_min:safe_max, ~ weighted.mean(.x, w = area_ha, na.rm = TRUE)),
            .groups = "drop") |>
  mutate(across(safe_min:safe_max, ~ if_else(is.nan(.x), NA_real_, .x)))

p_safe_hnfr <- ggplot(safe_hnfr, aes(x = age_class)) +
  geom_linerange(aes(ymin = safe_min, ymax = safe_max),
                 linewidth = 1, colour = "grey65", na.rm = TRUE) +
  geom_linerange(aes(ymin = lower, ymax = upper, colour = age_class),
                 linewidth = 6, na.rm = TRUE) +
  geom_point(aes(y = median), shape = 21, size = 2.8,
             fill = "white", colour = "black", stroke = 0.9, na.rm = TRUE) +
  geom_text(aes(y = median, label = paste0(round(median), "%")),
            nudge_x = 0.32, size = 3, hjust = 0, na.rm = TRUE) +
  facet_wrap(~ HNFR_table, nrow = 2, labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_colour_manual(values = age_cols_line, guide = "none") +
  scale_y_continuous(labels = label_percent(scale = 1), limits = c(0, 100)) +
  labs(
    title    = "Predicted age-class ranges and safe limits by fire regime (HNFR)",
    subtitle = paste("Area-weighted by subzone.", range_caption),
    x = NULL, y = "Proportion of HNFR area"
  ) +
  theme_seral +
  theme(panel.grid.major.x = element_blank())



