# 02_approach_2.R

# 
# estimate the fire cycles from published estimates. 
# convert the long term fire cycles to expected seral amounts based on survivorship model 
# estimate range of confidence + SD and max and min values 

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

# read in aoi with 50 km buffer
aoi <-  st_read(file.path(spatialDir, "AOI_50k.gpkg"))
aoi_wkt <- st_as_text(st_as_sfc(st_bbox(aoi)))

# read in the natural age class information 
nac_dir <- fs::path('../BuMo_Analysis/Age_class_analysis/sync-download')
#list.files(nac_dir)

# read in a single file with the HNFR areas and Map_labels
fr <- becfr |> 
  dplyr::filter(matched == TRUE) |> 
  select(HNFR, area_Ha, MAP_LABEL)


#   
# ##### TESTING METHODOLOGY #####
# # test run with 024 roll back - 6a version 
# fr6a <- fr |> 
#   filter(HNFR == "6a")
# 
# poly_vect <- vect(fr6a)
# 
# # 2024 fires 
# a6 <- st_read(fs::path(nac_dir, "age_2024_raw_6a.gpkg"))
# a6 <- rast(fs::path(nac_dir, "age_2024_6a.tif"))
# 
# # intersect fire regime with age class
# #out <- st_intersection(fr4a, a4)

# 4. Rasterize the polygon
# 'field' specifies which attribute column becomes the cell values
#output_rast <- rasterize(poly_vect, a6, field = "MAP_LABEL")

# Plot to verify
#plot(output_rast)

# ---- One HNFR: BEC polygons onto the age raster grid, then count cells --------------

#hnfr = "6a"
#year = 2024


###################################################################################
## Age class distribution by BEC subzone and HNFR, from the natural age rasters
## Continues from your setup (libraries, folders, `fr`, `nac_dir`)
###################################################################################

# ---- BC forest inventory age classes (VRI PROJ_AGE_CLASS_CD) ---------------------
age_class_key <- tribble(
  ~age_class, ~age_label,
  1,          "1-20",
  2,          "21-40",
  3,          "41-60",
  4,          "61-80",
  5,          "81-100",
  6,          "101-120",
  7,          "121-140",
  8,          "141-250",
  9,          "251+"
)
age_breaks <- c(-Inf, 20, 40, 60, 80, 100, 120, 140, 250, Inf)


# ---- One HNFR: BEC polygons onto the age raster grid, then count cells --------------
summarise_age <- function(hnfr, year = 2024) {

  #hnfr = "6a"
  #year = 2024
  
  age_file <- fs::path(nac_dir, paste0("age_", year, "_", hnfr, ".tif"))
  if (!file.exists(age_file)) {
    message("No age raster for HNFR ", hnfr, ": ", age_file)
    return(NULL)
  }
  
  age <- rast(age_file)
  names(age) <- "age"
  
  # # Rasters should be 25 m; warn if one isn't
  # if (!isTRUE(all.equal(res(age), c(25, 25)))) {
  #   warning("HNFR ", hnfr, ": age raster resolution is ", paste(res(age), collapse = " x "),
  #           " m, not 25 m")
  # }
  # 
  # BEC polygons for this HNFR, in the age raster's CRS
  polys <- fr |>
    filter(HNFR == hnfr) |>
    st_transform(st_crs(crs(age))) |>
    vect()
  
  # Trim the age raster to the BEC polygons' extent (faster), then rasterize
  # BEC onto the age grid so both line up cell for cell
  age <- crop(age, polys, snap = "out")
  bec <- rasterize(polys, age, field = "MAP_LABEL")
  names(bec) <- "bec_code"
  
  # Use the MAP_LABEL raster as a mask: only cells inside the BEC polygons are
  # kept. Cells outside the mask are removed; cells inside the mask with no
  # age stay NA and are reported as "No age (NA)"
  
  # Category table: numeric code -> MAP_LABEL
  lookup <- cats(bec)[[1]]
  lookup <- tibble(bec_code = as.numeric(lookup[[1]]), MAP_LABEL = as.character(lookup[[2]]))
  levels(bec) <- NULL
  
  age <- mask(age, bec)
  
  # Count every BEC x age combination (block-wise, fine for big rasters).
  # useNA = TRUE keeps NA ages; rows with no BEC code (outside the mask) are dropped.
  tab <- crosstab(c(bec, age), long = TRUE, useNA = TRUE)
  names(tab) <- c("bec_code", "age", "n_cells")
  tab <- tab[!is.na(tab$bec_code), ]
  
  # Check: NA ages are counted inside the mask only
  n_mask <- global(!is.na(bec), "sum", na.rm = TRUE)[[1]]
  stopifnot(sum(tab$n_cells) == n_mask)
  
  cell_ha <- prod(res(age)) / 10000      # 25 m cells = 0.0625 ha
  
   tab |>
    mutate(
      bec_code = as.numeric(bec_code),
      age      = as.numeric(age),
      area_ha  = round(as.numeric(n_cells) * cell_ha,0),
      HNFR     = hnfr,
      year     = year
    ) |>
    left_join(lookup, by = "bec_code") |>
    select(HNFR, year, MAP_LABEL, age, n_cells, area_ha)
}

# ---- Run for every HNFR that has an age raster ----------------------------------------
hnfrs <- sort(unique(st_drop_geometry(fr$HNFR)))

# drop 4b and 8 from testing 
hnfrs <- hnfrs[c(1,3,4)]
hnfrs

bec_age <- map(hnfrs, summarise_age) |>
  bind_rows() |>
  mutate(
    subzone   = sub("[0-9].*$", "", MAP_LABEL),
    age_class = cut(age, breaks = age_breaks, labels = FALSE, right = TRUE)   # NA age stays NA
  ) |>
  left_join(age_class_key, by = "age_class") |>
  mutate(age_label = if_else(is.na(age), "No age (NA)", age_label))


bec_age
# Cell-level table: HNFR x MAP_LABEL x age (years), for any other summaries
write.csv(bec_age, fs::path(dataOutDir, "bumo_age_bec_2024_test.csv"), row.names = FALSE)

# ---- Summary: area and % by HNFR, subzone and BC age class --------------------------------
# pct      = % of all subzone area, including cells with no age
# pct_aged = % of subzone area that has an age (NA cells excluded)
subzone_age <- bec_age |>
  group_by(HNFR, subzone, age_class, age_label) |>
  summarise(area_ha = sum(area_ha), .groups = "drop") |>
  complete(nesting(HNFR, subzone), nesting(age_class, age_label),
           fill = list(area_ha = 0)) |>
  group_by(HNFR, subzone) |>
  mutate(
    pct      = area_ha / sum(area_ha) * 100,
    pct_aged = if_else(is.na(age_class), NA_real_,
                       area_ha / sum(area_ha[!is.na(age_class)]) * 100)
  ) |>
  ungroup() |>
  arrange(HNFR, subzone, age_class)

# Wide version: one row per subzone, % in each age class
subzone_age_wide <- subzone_age |>
  mutate(age_col = if_else(is.na(age_class), "no_age",
                           paste0("ac", age_class, " (", age_label, ")"))) |>
  select(HNFR, subzone, age_col, pct) |>
  pivot_wider(names_from = age_col, values_from = pct) |>
  left_join(subzone_age |>
              group_by(HNFR, subzone) |>
              summarise(total_ha = sum(area_ha), .groups = "drop"),
            by = c("HNFR", "subzone")) |>
  relocate(total_ha, .after = subzone) |>
  relocate(any_of("no_age"), .after = last_col())

subzone_age_wide

#write.csv(subzone_age,      fs::path(dataOutDir, "bumo_natural_age_class_subzone.csv"),      row.names = FALSE)
#write.csv(subzone_age_wide, fs::path(dataOutDir, "bumo_natural_age_class_subzone_wide.csv"), row.names = FALSE)

# ---- Plot: age class distribution by subzone ------------------------------------------
p_age <- subzone_age |>
  filter(!is.na(age_class)) |>                       # aged area only
  mutate(age_label = factor(age_label, levels = age_class_key$age_label)) |>
  ggplot(aes(x = age_label, y = pct_aged)) +
  geom_col(fill = "#1B7837", width = 0.75) +
  facet_wrap(~ paste0(subzone, " (HNFR ", HNFR, ")")) +
  scale_y_continuous(labels = label_percent(scale = 1)) +
  labs(
    title = "Natural age class distribution by subzone",
    subtitle = "Share of the subzone area that has an age (cells with no age excluded)",
    x = "BC age class (years)", y = "Proportion of aged subzone area"
  ) +
  theme_minimal(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold"))

p_age


###########################################################################
## Test the Roll back per year 


# from the testing above we now have to 2024 and 2010 roll back starting points 

# 2024 - target phase 3 - (2004 - 2025)
# 2010 - roll back by decage to 1800 (phase 1 and 2) 


###################################################################################
## 5.3 Roll-back of age classes (Murphy 1985, as described by Andison 1998)
##
## Recreates historical age-class snapshots at 10-year steps. At each step the
## area in age class 1 (0-9 years) is the area disturbed in that decade. It is
## reallocated to the older classes in proportion to their area, class 1 is
## dropped, and the remaining classes shift one step younger:
##
##     A'[j-1] = A[j] * (1 + A[1] / sum(A[k], k >= 2)),   j = 2, ..., n
##
## Input: the cell table written by bec_age_class_from_rasters.R
## (bumo_natural_age_bec_cells.csv: HNFR, year, MAP_LABEL, subzone, age, area_ha).
###################################################################################

library(dplyr)
library(tidyr)
library(purrr)
library(ggplot2)
library(scales)

# ---- Input: output of the raster age summary ---------------------------------------
bec_age <- read.csv(fs::path(dataOutDir, "bumo_natural_age_bec_cells.csv")) |>
  mutate(HNFR = as.character(HNFR))



# ---- Settings -------------------------------------------------------------
start_year   <- unique(bec_age$year)   # year the age data represent (2024)
stopifnot(length(start_year) == 1)     # one age year at a time
stop_year    <- 1800   # earliest snapshot to attempt
step_yrs     <- 10     # width of each age class and each roll-back step
min_old_pct  <- 5      # stop once stands old enough to inform the step are < 5% of the area

age_levels <- c("Young", "Mid", "Mature", "Old")

# ---- 1. Start-year age-class vector for each HNFR x subzone ----------------------
# Class j covers ages [10(j - 1), 10j); class 1 = 0-9 years. Cells with no age are
# left out, so proportions are of the aged area.
age_vectors <- bec_age |>
  filter(!is.na(age)) |>
  mutate(cls = floor(age / step_yrs) + 1) |>
  group_by(HNFR, subzone, cls) |>
  summarise(area_ha = sum(area_ha), .groups = "drop") |>
  group_by(HNFR, subzone) |>
  complete(cls = seq_len(max(cls)), fill = list(area_ha = 0)) |>
  arrange(cls, .by_group = TRUE) |>
  summarise(A = list(area_ha), .groups = "drop")

# ---- 2. Roll-back for one age-class vector ---------------------------------------
rollback <- function(A) {
  total     <- sum(A)
  # share of the start-year area at least a given age (used for the stop rule)
  share_older <- rev(cumsum(rev(A))) / total            # share_older[j] = area in class >= j
  
  snaps <- list()
  dist  <- list()
  step  <- 0
  
  repeat {
    year <- start_year - step * step_yrs
    snaps[[length(snaps) + 1]] <- tibble(snapshot = year, cls = seq_along(A), area_ha = A)
    
    # Stop: next step reaches before stop_year, too few classes left, or too
    # little start-year area old enough to inform the next step
    next_step <- step + 1
    if (start_year - next_step * step_yrs < stop_year) break
    if (length(A) < 2 || sum(A[-1]) <= 0) break
    if (next_step + 1 > length(share_older) ||
        share_older[next_step + 1] * 100 < min_old_pct) break
    
    a1 <- A[1]
    dist[[length(dist) + 1]] <- tibble(
      decade_start = year - step_yrs,
      decade_end   = year,
      disturbed_ha = a1,
      disturbed_pct = a1 / total * 100
    )
    
    A    <- A[-1] * (1 + a1 / sum(A[-1]))     # reallocate class 1, shift one class younger
    step <- next_step
  }
  
  list(snapshots = bind_rows(snaps), disturbance = bind_rows(dist))
}

rolled <- age_vectors |>
  mutate(out = map(A, rollback))

# ---- 3. Snapshots: area by 10-year class, and by seral stage --------------------------
snapshots <- rolled |>
  select(HNFR, subzone, out) |>
  mutate(out = map(out, "snapshots")) |>
  unnest(out) |>
  mutate(age_min = (cls - 1) * step_yrs, age_max = cls * step_yrs - 1)

# Seral breaks by subzone from the approach 1 age class table
breaks <- read.csv(fs::path(dataOutDir, "bumo50k_bec_age_class.csv")) |>
  select(-any_of("X")) |>
  filter(!is.na(early_mid)) |>
  mutate(subzone = sub("[0-9].*$", "", MAP_LABEL)) |>
  distinct(subzone, early_mid, mid_mature, mature_old)

seral_snapshots <- snapshots |>
  inner_join(breaks, by = "subzone") |>
  mutate(
    age_class = case_when(
      age_min < early_mid  ~ "Young",
      age_min < mid_mature ~ "Mid",
      age_min < mature_old ~ "Mature",
      TRUE                 ~ "Old"
    ),
    age_class = factor(age_class, levels = age_levels)
  ) |>
  group_by(HNFR, subzone, snapshot, age_class) |>
  summarise(area_ha = sum(area_ha), .groups = "drop") |>
  complete(nesting(HNFR, subzone, snapshot), age_class, fill = list(area_ha = 0)) |>
  group_by(HNFR, subzone, snapshot) |>
  mutate(pct = area_ha / sum(area_ha) * 100) |>
  ungroup()

# ---- 4. Disturbance by decade and implied fire cycle ------------------------------------
disturbance <- rolled |>
  select(HNFR, subzone, out) |>
  mutate(out = map(out, "disturbance")) |>
  unnest(out)

fire_cycle <- disturbance |>
  group_by(HNFR, subzone) |>
  summarise(
    first_snapshot   = min(decade_start),
    n_decades        = n(),
    mean_dist_pct    = mean(disturbed_pct),               # % of area per decade
    # fire cycle (years) from the mean decadal disturbance rate, assuming a
    # constant annual rate: p_decade = 1 - exp(-step / cycle)
    fire_cycle_yrs   = -step_yrs / log(1 - mean_dist_pct / 100),
    .groups = "drop"
  )

# ---- 5. Historical range of variability across snapshots -------------------------------
# The start-year snapshot is current conditions, so it is left out of the HRV
hrv <- seral_snapshots |>
  filter(snapshot < start_year) |>
  group_by(HNFR, subzone, age_class) |>
  summarise(
    n_snapshots = n(),
    hrv_min     = min(pct),
    hrv_p10     = quantile(pct, 0.10),
    hrv_median  = median(pct),
    hrv_p90     = quantile(pct, 0.90),
    hrv_max     = max(pct),
    .groups = "drop"
  ) |>
  left_join(
    seral_snapshots |> filter(snapshot == start_year) |>
      select(HNFR, subzone, age_class, current_pct = pct),
    by = c("HNFR", "subzone", "age_class")
  )

fire_cycle
hrv

write.csv(snapshots,       fs::path(dataOutDir, "bumo_rollback_snapshots_10yr.csv"),   row.names = FALSE)
write.csv(seral_snapshots, fs::path(dataOutDir, "bumo_rollback_snapshots_seral.csv"),  row.names = FALSE)
write.csv(disturbance,     fs::path(dataOutDir, "bumo_rollback_disturbance.csv"),      row.names = FALSE)
write.csv(fire_cycle,      fs::path(dataOutDir, "bumo_rollback_fire_cycle.csv"),       row.names = FALSE)
write.csv(hrv,             fs::path(dataOutDir, "bumo_rollback_hrv.csv"),              row.names = FALSE)

# ---- 6. Plots ---------------------------------------------------------------------
age_cols <- c(Young = "#A6D854", Mid = "#4DAC26", Mature = "#1B7837", Old = "#00441B")

# Seral composition through time
p_rollback <- ggplot(seral_snapshots, aes(x = snapshot, y = pct, fill = age_class)) +
  geom_area(position = position_stack(reverse = TRUE)) +
  facet_wrap(~ paste0(subzone, " (HNFR ", HNFR, ")")) +
  scale_fill_manual(values = age_cols, name = "Age class") +
  scale_y_continuous(labels = label_percent(scale = 1), expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  labs(
    title    = "Reconstructed age-class composition by decade (roll-back)",
    subtitle = paste0("Murphy (1985) roll-back from ", start_year, " age data, ",
                      step_yrs, "-year steps"),
    x = "Snapshot year", y = "Proportion of aged area"
  ) +
  theme_minimal(base_size = 11) +
  theme(legend.position = "top", strip.text = element_text(face = "bold"),
        panel.spacing = unit(0.8, "lines"))

# Area disturbed by decade
p_disturbance <- ggplot(disturbance, aes(x = decade_start + step_yrs / 2, y = disturbed_pct)) +
  geom_col(width = step_yrs * 0.85, fill = "#B2182B") +
  facet_wrap(~ paste0(subzone, " (HNFR ", HNFR, ")")) +
  scale_y_continuous(labels = label_percent(scale = 1)) +
  labs(
    title = "Reconstructed area disturbed per decade",
    x = "Decade", y = "Area disturbed (% of unit)"
  ) +
  theme_minimal(base_size = 11) +
  theme(strip.text = element_text(face = "bold"))

p_rollback
p_disturbance
