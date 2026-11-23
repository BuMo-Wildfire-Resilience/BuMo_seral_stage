# 01_data inputs and checks 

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

## read in the fire regime 
hnfr <- st_read(file.path(spatialDir, "HNFR_clean_2500ha50km.gpkg"))

# read in forested landbase 
hflb <-  st_read(file.path(spatialDir, "HFLB", "hflb_clipped_aoi50.gpkg"))
hflb <- hflb |> filter(hflb =="hflb")

# mask the forest - remove non-forest areas 
hnfr_forest <- st_intersection(hnfr, hflb)
hnfr_forest <- hnfr_forest |> 
  st_buffer(dist = 0)

hnfr_forest
st_write(hnfr_forest, fs::path(spatialOutDir, "BEC_hnfr_BuMo_test1.gpkg"), append = FALSE)



# fix geometry 

# try a second option: 
#mask <- hflb
#mask_u <- st_union(st_geometry(mask)) |> st_make_valid()
#hnfr_masked <- st_difference(hnfr, mask_u)
#st_write(hnfr_masked, fs::path(spatialOutDir, "BEC_hnfr_BuMo_test2.gpkg"), append = FALSE)


# hnfr_masked1 <- st_intersection(hnfr, mask_u)
# st_write(hnfr_masked1, fs::path(spatialOutDir, "BEC_hnfr_BuMo_test3.gpkg"), append = FALSE)



#mapview::mapview(hnfr_forest,  zcol='fr')


#st_write(hflb , fs::path(spatialDir, "HFLB", "hflb_mask_aoi50.gpkg"))

# read in BEC zones as check 
bec <- st_read(fs::path(spatialOutDir, "BEC_BuMo.gpkg"))

bec_key <- tribble(
  ~MAP_LABEL, ~HNFR_table,
  "SBPSmc",  "4a",
  "SBSdk",   "4a",
  "SBSdw3",  "4a",
  "SBSdw2",  "4a",  # placeholer for 50km buffer 
  "SBPSxc",  "4a",  # placeholer for 50km buffer 
  "SBSmc2",  "4b",
  "SBSmc3",  "4b",
  "SBPSdc",  "4a",  # placeholer for 50km buffer 
  "SBPSmk",  "4b",  # placeholer for 50km buffer 
  "SBSmk1",  "4b",  # placeholer for 50km buffer 
  "MSxv",  "4a",  # placeholer for 50km buffer 
  "ESSFmc",  "6b",
  "ESSFmcw", "6b",
  "ESSFxv1","6b", # placeholer for 50km buffer 
  "ESSFxvp","6b", # placeholer for 50km buffer 
  "ICHmc1",  "6a",
  "ICHmc2",  "6a",
  "BWBSdk" , "7" , # placeholer for 50km buffer 
  "ESSFmv1", "7",
  "ESSFmv3", "7",
  "SBSwk3",  "7",
  "SBSwk3a",  "7", # placeholer for 50km buffer 
  "CWHds2",  "7",  # placeholer for 50km buffer 
  "MHmm1",   "8", # placeholer for 50km buffer 
  "MHmm2",   "8",
  "MHmmp",   "8",
  "CWHms2",  "8",# placeholer for 50km buffer 
  "CWHws1",  "8",
  "CWHws2",  "8",
  "CWHvm1", "8", # placeholer for 50km buffer 
  "CWHvm2", "8", # placeholer for 50km buffer 
  "ESSFmk",  "8",
  "ESSFwv",  "8",
  "BAFAun",  "8",
  "BAFAunp", "8",
  "CMAun",   "8",
  "CMAunp",  "8",
  "ESSFmcp", "8",
  "ESSFmkp", "8",
  "ESSFmkw", "8",
  "ESSFmvp", "8",
  "ESSFwvp", "8",
  "ESSFwvw", "8",
  "ESSFmw", "8"  # placemarker for 50km buffer
)


####################################################3
# check 1: 
# review which bec zones are in each fire regime 
hnfr_bec <- st_intersection(hnfr, bec) 

hnfr_bec1 <- hnfr_bec |> 
  st_buffer(dist = 0) |> 
  left_join(bec_key) |> 
  mutate(matched = ifelse(HNFR_table == HNFR, T, F)) |> 
  mutate(area_Ha = as.numeric(st_area(geom) * 0.0001))


# # if the MAP_LABEL is not in the HNFR grouping (according to the tabel then flag this polygon)
# hnfr_bec2 <- hnfr_bec1 |> 
#   left_join(bec_key) |> 
#   mutate(matched = ifelse(HNFR_table == HNFR, T, F))

st_write(hnfr_bec1, fs::path(spatialOutDir, "BEC_hnfr_BuMo.gpkg"), append = FALSE)


# for each polygon 

hnfr_bec1 <- hnfr_bec1 |> 
  mutate(bec_match = case_when(
    HNFR =
    
  ))


hnfr_bec_df <- hnfr_bec1 |> 
  st_drop_geometry() |> 
  group_by(HNFR, MAP_LABEL) |> 
  dplyr::summarise(Area=sum(area_Ha), min_area_Ha=min(area_Ha)) |> 
  dplyr::arrange(HNFR)
  
  distinct()
  
# Cross tabulate BUMO's regime with BEC
HNFR_up %>%
  st_drop_geometry() %>%
  dplyr::count(BEC_variant,HNFR)

HNFR_up_summary<-HNFR_up %>%
  st_drop_geometry() %>%
  group_by(BEC_variant,HNFR) %>%
  dplyr::summarise(Area=sum(area_Ha), min_area_Ha=min(area_Ha)) %>%
  dplyr::arrange(HNFR)

HNFR_dissolved <- HNFR_up %>%
  group_by(HNFR) %>%
  dplyr::summarise(area_Ha = sum(area_Ha), .groups = "drop") %>%
  st_make_valid() %>%
  st_cast("MULTIPOLYGON") %>%
  st_cast("POLYGON")



HNFR_up <- bec %>%
  left_join(bec_key) %>%
  st_cast("MULTIPOLYGON") %>%
  st_cast("POLYGON") %>%
  mutate(area_Ha = as.numeric(st_area(.) * 0.0001))

#mapview::mapview(HNFR_up, zcol='fr') + 
#mapview::mapview(bec,zcol='MAP_LABEL')

write_sf(HNFR_up, file.path(spatialOutDir,"HNFR_up.gpkg"))

# Cross tabulate BUMO's regime with BEC
HNFR_up %>%
  st_drop_geometry() %>%
  dplyr::count(BEC_variant,HNFR)

HNFR_up_summary<-HNFR_up %>%
  st_drop_geometry() %>%
  group_by(BEC_variant,HNFR) %>%
  dplyr::summarise(Area=sum(area_Ha), min_area_Ha=min(area_Ha)) %>%
  dplyr::arrange(HNFR)

HNFR_dissolved <- HNFR_up %>%
  group_by(HNFR) %>%
  dplyr::summarise(area_Ha = sum(area_Ha), .groups = "drop") %>%
  st_make_valid() %>%
  st_cast("MULTIPOLYGON") %>%
  st_cast("POLYGON")

mapview(HNFR_dissolved,zcol='HNFR')+mapview(HNFR_up,zcol='HNFR')
write_sf(HNFR_dissolved, file.path(spatialOutDir, "HNFR_dissolved.gpkg"))

HNFR_dissolved_summary <- HNFR_up %>%
  st_drop_geometry() %>%
  group_by(HNFR) %>%
  dplyr::summarise(total_area_Ha = sum(area_Ha), min_area_Ha = min(area_Ha)) %>%
  dplyr::arrange(HNFR)

# Absorb polygons below each threshold into their largest touching neighbour.
# The neighbour graph is computed once and reused across all thresholds.
thresholds <- c(100, 500, 1000, 2500, 5000, 10000)

suppressWarnings({
  HNFR_base <- HNFR_dissolved %>%
    mutate(orig_area_Ha = as.numeric(st_area(.) * 0.0001),
           part_area_Ha = orig_area_Ha)
  
  message("Computing neighbour graph (shared across all thresholds)...")
  nb <- st_touches(HNFR_base, HNFR_base)
  n  <- nrow(HNFR_base)
  
  threshold_summaries <- list()
  
  for (min_area_threshold in thresholds) {
    message("\n--- Threshold: ", min_area_threshold, " ha ---")
    
    # Reset labels and areas for each threshold run
    HNFR_parts <- HNFR_base
    
    pass <- 0L
    repeat {
      small_idx <- which(HNFR_parts$part_area_Ha < min_area_threshold)
      if (length(small_idx) == 0L) break
      
      pass <- pass + 1L
      small_idx <- small_idx[order(HNFR_parts$part_area_Ha[small_idx])]
      n_changed <- 0L
      
      pb <- cli::cli_progress_bar(
        glue::glue("Pass {pass}: absorbing {length(small_idx)} polygons"),
        total = length(small_idx)
      )
      for (i in small_idx) {
        cli::cli_progress_update(id = pb)
        nbrs <- setdiff(nb[[i]], i)
        if (length(nbrs) == 0L) next
        HNFR_parts$HNFR[i] <- HNFR_parts$HNFR[nbrs[which.max(HNFR_parts$part_area_Ha[nbrs])]]
        n_changed <- n_changed + 1L
      }
      cli::cli_progress_done(id = pb)
      
      if (n_changed == 0L) break
      
      HNFR_vec   <- HNFR_parts$HNFR
      edge_list <- do.call(rbind, lapply(seq_len(n), function(i) {
        j <- nb[[i]][nb[[i]] > i & HNFR_vec[nb[[i]]] == HNFR_vec[i]]
        if (length(j) == 0L) return(NULL)
        cbind(i, j)
      }))
      g    <- igraph::make_empty_graph(n, directed = FALSE)
      if (!is.null(edge_list)) g <- igraph::add_edges(g, t(edge_list))
      comp <- igraph::components(g)$membership
      comp_area <- tapply(HNFR_parts$orig_area_Ha, comp, sum)
      HNFR_parts$part_area_Ha <- comp_area[comp]
    }
    
    HNFR_clean_t <- HNFR_parts %>%
      group_by(HNFR) %>%
      dplyr::summarise(.groups = "drop") %>%
      st_make_valid() %>%
      mutate(area_Ha = as.numeric(st_area(.) * 0.0001))
    
    # Post-dissolve cleanup for slivers introduced by st_make_valid()
    message("Post-dissolve cleanup...")
    parts <- HNFR_clean_t %>%
      st_cast("POLYGON") %>%
      mutate(orig_area_Ha = as.numeric(st_area(.) * 0.0001),
             part_area_Ha = orig_area_Ha)
    
    nb_post <- st_touches(parts, parts)
    np      <- nrow(parts)
    
    pass <- 0L
    repeat {
      small_idx <- which(parts$part_area_Ha < min_area_threshold)
      if (length(small_idx) == 0L) break
      
      pass <- pass + 1L
      small_idx <- small_idx[order(parts$part_area_Ha[small_idx])]
      has_nbrs  <- lengths(nb_post[small_idx]) > 0L
      n_changed <- 0L
      
      pb <- cli::cli_progress_bar(
        glue::glue("Cleanup pass {pass}: absorbing {length(small_idx)} polygons"),
        total = length(small_idx)
      )
      for (k in which(has_nbrs)) {
        cli::cli_progress_update(id = pb)
        i    <- small_idx[k]
        nbrs <- nb_post[[i]]
        parts$HNFR[i] <- parts$HNFR[nbrs[which.max(parts$part_area_Ha[nbrs])]]
        n_changed <- n_changed + 1L
      }
      cli::cli_progress_done(id = pb)
      
      iso_idx <- small_idx[!has_nbrs]
      if (length(iso_idx) > 0L) {
        nearest <- st_nearest_feature(parts[iso_idx, ], parts[-iso_idx, ])
        parts$HNFR[iso_idx] <- parts$HNFR[-iso_idx][nearest]
        n_changed <- n_changed + length(iso_idx)
      }
      
      if (n_changed == 0L) break
      
      HNFR_vec   <- parts$HNFR
      edge_list <- do.call(rbind, lapply(seq_len(np), function(i) {
        j <- nb_post[[i]][nb_post[[i]] > i & HNFR_vec[nb_post[[i]]] == HNFR_vec[i]]
        if (length(j) == 0L) return(NULL)
        cbind(i, j)
      }))
      g    <- igraph::make_empty_graph(np, directed = FALSE)
      if (!is.null(edge_list)) g <- igraph::add_edges(g, t(edge_list))
      comp <- igraph::components(g)$membership
      comp_area <- tapply(parts$orig_area_Ha, comp, sum)
      parts$part_area_Ha <- comp_area[comp]
    }
    
    HNFR_clean_t <- parts %>%
      group_by(HNFR) %>%
      dplyr::summarise(.groups = "drop") %>%
      st_make_valid() %>%
      mutate(area_Ha = as.numeric(st_area(.) * 0.0001))
    
    write_sf(HNFR_clean_t,
             file.path(spatialOutDir, paste0("HNFR_clean_", min_area_threshold, "ha.gpkg")))
    
    tab_name <- paste0("min_", min_area_threshold, "ha")
    threshold_summaries[[tab_name]] <- HNFR_clean_t %>%
      st_cast("POLYGON") %>%
      mutate(part_area_Ha = as.numeric(st_area(.) * 0.0001)) %>%
      st_drop_geometry() %>%
      group_by(HNFR) %>%
      dplyr::summarise(total_area_Ha = sum(part_area_Ha), min_area_Ha = min(part_area_Ha)) %>%
      dplyr::arrange(HNFR)
    
    # Keep the 1000 ha result as the default HNFR_clean
    if (min_area_threshold == 1000) HNFR_clean <- HNFR_clean_t
  }
})

mapview(HNFR_dissolved, zcol = 'HNFR') + mapview(HNFR_clean, zcol = 'HNFR')

write.xlsx(c(list(HNFR_up_summary       = HNFR_up_summary,
                  HNFR_dissolved_summary = HNFR_dissolved_summary),
             threshold_summaries),
           file.path(dataOutDir, 'HNFR_summary.xlsx'))





























