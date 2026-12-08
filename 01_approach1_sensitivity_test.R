#02: Sensitivity to c value using approach 1. 
# this borrrows the basis of approach 1 script and tests the impact of varying the 
# c parameter. 
# published values = between 1 (no impact of fire ignition and age), 1.2 (Andison) and 4.5 in BNWT (Johnson 1978)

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



############################################################################

# read in the prepared file 
bdf <- read.csv( fs::path(dataOutDir, "bumo50k_forest_bec_hnfr_area_pc.csv"))

age_levels <- c("Young", "Mid", "Mature", "Old")
hnfr_lab   <- function(x) paste("HNFR", x)

theme_seral <- theme_minimal(base_size = 11) +
  theme(
    panel.grid.minor = element_blank(),
    strip.text       = element_text(face = "bold"),
    plot.title       = element_text(face = "bold")
  )

subzone_area <- bdf |>
  select(-any_of("X")) |>
  transmute(subzone, HNFR_table = as.character(HNFR), area_ha = becfr_area_ha) |>
  group_by(subzone, HNFR_table) |>
  summarise(area_ha = sum(area_ha), .groups = "drop")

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
fire_regime_bec <- read.csv(fs::path(dataOutDir, "bumo50k_bec_age_class.csv"))

############################################################################
# Set up table with the values to test, this can also be input from a table 
fire_interval_key <- read.csv(fs::path(dataOutDir, "bumo50k_bec_fire_interval_key.csv"))

# Run BuMo estimates 
fire_run <- fire_interval_key |> 
  group_by(subzone) |> 
  mutate(lci = fr_bumo_min, 
         upi = fr_bumo_max) |> 
  rowwise() |> 
  mutate(fmedian = median(c(fr_bumo_min,fr_bumo_max), na.rm = T))|> 
  select(subzone, lci,upi,fmedian) |> 
  distinct()

# add estimates for SE if missing using formular in Andison 
# applied the formular  = dif <- -2.56 + 0.1834 * median value, # with upper and lower 
# confidence intervals = median plus or minus dif value. 

fire_run <- fire_run |> 
  rowwise() |> 
  mutate(dif = ifelse(is.na(upi), (-2.56 + 0.1834 * lci), NA)) |> 
  mutate(flci = ifelse(is.na(dif), lci, fmedian - dif),
         fuci = ifelse(is.na(dif), upi, fmedian + dif)) |> 
  select(-"lci", -"upi", -"dif" )

fire_run_long <- fire_run |>
  pivot_longer(
    cols      = -subzone,
    names_to  = "type",
    values_to = "time"
  )




#####################################################################
## Sensitivity analysis: Weibull shape parameter (c)
#####################################################################
# Re-runs the survivorship model for c = 0.1 to 2 using the same age breaks
# (fire_regime_bec) and fire cycles (fire_run_long) as the baseline above

c_grid   <- seq(0.1, 2, by = 0.1)   # shape values to test
c_ref    <- 1                       # baseline used above (c = 1 = negative exponential)
c_report <- c(0.1, 0.5, 1, 1.5, 2)  # values for the summary table

# Line-friendly palette (the pale Young colour above is hard to see as a line)
age_cols_line <- c(Young = "#A6D854", Mid = "#4DAC26", Mature = "#1B7837", Old = "#00441B")

ref_line <- geom_vline(xintercept = c_ref, linetype = "dashed", colour = "grey50")

# ---- Inputs: one row per subzone x fire-cycle type -----------------------
sens_inputs <- fire_regime_bec |>
  filter(!is.na(early_mid)) |>
  distinct(subzone, HNFR_table, early_mid, mid_mature, mature_old) |>
  inner_join(
    fire_run_long |> ungroup() |> distinct(),
    by = "subzone", relationship = "many-to-many"
  )

# ---- Run the model across all c values ------------------------------------
sens_results <- expand_grid(sens_inputs, c = c_grid) |>
  mutate(age_class_props(early_mid, mid_mature, mature_old, time, c))

sens_long <- sens_results |>
  pivot_longer(all_of(age_levels), names_to = "age_class", values_to = "prop") |>
  mutate(age_class = factor(age_class, levels = age_levels))

# Per subzone: lci / median / upi at each c
sens_subzone <- sens_long |>
  select(subzone, HNFR_table, c, age_class, type, prop) |>
  pivot_wider(names_from = type, values_from = prop, values_fn = mean) |>
  rename(median = fmedian)

# Per HNFR: area-weighted lci / median / upi at each c
sens_hnfr <- sens_long |>
  inner_join(subzone_area, by = c("subzone", "HNFR_table")) |>
  group_by(HNFR_table, c, age_class, type) |>
  summarise(prop = weighted.mean(prop, w = area_ha, na.rm = TRUE), .groups = "drop") |>
  mutate(prop = if_else(is.nan(prop), NA_real_, prop)) |>
  pivot_wider(names_from = type, values_from = prop) |>
  rename(median = fmedian)

# Summary table at selected c values (percent)
sens_table <- sens_hnfr |>
  filter(round(c, 2) %in% c_report) |>
  mutate(across(all_of(c("flci", "median", "fuci")), ~ round(.x * 100, 1))) |>
  arrange(HNFR_table, c, age_class)


# ---- Sens plot 1: all age classes vs c, by HNFR ------------------------------
p_sens_lines <- ggplot(sens_hnfr, aes(x = c, colour = age_class, fill = age_class)) +
  ref_line +
  geom_ribbon(aes(ymin = pmin(flci, fuci), ymax = pmax(flci, fuci)),
              alpha = 0.25, colour = NA, na.rm = TRUE) +
  geom_line(aes(y = median), linewidth = 0.9) +
  facet_wrap(~ HNFR_table, nrow = 2, labeller = labeller(HNFR_table = hnfr_lab)) +
  scale_colour_manual(values = age_cols_line, name = "Age class") +
  scale_fill_manual(values = age_cols_line, name = "Age class") +
  scale_y_continuous(labels = percent, limits = c(0, 1)) +
  labs(
    title    = "Sensitivity of predicted age-class distribution to Weibull shape (c)",
    subtitle = "Area-weighted by subzone. Line = median fire cycle; band = lci to upi; dashed = baseline (c = 1)",
    x = "Weibull shape parameter (c)", y = "Proportion of HNFR area"
  ) +
  theme_seral +
  theme(legend.position = "top")

