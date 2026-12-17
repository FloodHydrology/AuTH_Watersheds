#-------------------------------------------------------------------------------
# Title:   Candidate Storm Daniel landslides at Pertouli from Sentinel-2
# Purpose: Flag candidate landslide scars by comparing cloud-free Sentinel-2
#          composites from before and after Storm Daniel (Sept 4-7, 2023),
#          corrected for normal seasonal change using a storm-free control year
#          (2022). Take each scar's highest point on the pre-Daniel DEM as its
#          initiation point. The valley floor is masked out first.
#
#          THESE ARE CANDIDATES, NOT A LANDSLIDE INVENTORY. Every candidate is
#          checked by eye in the verification app (app/verify_landslides/)
#          before it goes into the regression.
#
# METHOD (follows Valkaniotis et al. 2024 and Aris Kastridis's NDVI approach) ---
# 1. Mask cloud, shadow and nodata in every scene with the scene
#    classification layer (SCL).
# 2. For each year, pre composite = per-pixel median of clear scenes Aug 1 -
#    Sept 3; post composite = per-pixel median of clear scenes Sept 8 - Oct 15.
#    2023 = event year, 2022 = control year (same calendar windows).
# 3. Change indices per year:
#      dNDVI  = NDVI_post - NDVI_pre             (vegetation loss is negative)
#      dRedND = (red_post - red_pre) / (red_post + red_pre)
#               (Valkaniotis et al. 2024 red-band normalized difference;
#                fresh bare soil and rock is positive)
# 4. Seasonal correction: excess change = event-year change - control-year
#    change, pixel by pixel. This removes change that happens every year
#    between these windows (phenology, lower sun, deeper terrain shadow).
# 5. Valley-floor mask: channels = D8 catchment area >= 10 ha; pixels whose
#    HAND (height above nearest drainage, WhiteboxTools, R/04) is <= 2 m are
#    removed. A 10 m pixel is removed if ANY of its four 5 m DEM cells is
#    <= 2 m, because scoured channel pixels bleed into their neighbours.
#    This removes channel scour and flood deposition (and, unavoidably, bank
#    failures and fill failures on valley-bottom roads).
# 6. Candidate pixel = outside the valley floor AND vegetated before (2023
#    NDVI_pre >= 0.4) AND slope >= 15 deg AND it passes BOTH change tests:
#      (a) 2023 change alone: dNDVI below and dRedND above their thresholds
#      (b) excess change (2023 - 2022): same, on the excess layers
#    (a) rejects artifacts of the control year itself (e.g., haze or green-up
#    in 2022 that would otherwise appear as a 2023 loss); (b) rejects change
#    that happens every year (sun angle, shadow, phenology).
#    Thresholds = median -/+ k x MAD of forest pixels outside the valley
#    floor, with fixed floors.
# 7. Join touching candidate pixels (8-neighbour) into scars; drop scars
#    smaller than min_px pixels.
# 8. Initiation point = highest 5 m DEM cell inside each scar. Its D8
#    catchment area is recorded (scars in small unmasked channels < 10 ha can
#    be debris flows; label them in the verification app).
#
# DATA SOURCES ------------------------------------------------------------------
# - Sentinel-2 L2A scenes from R/03_sentinel2_download.R (Contains modified
#   Copernicus Sentinel data 2022-2023; Earth Search / AWS Open Data).
# - Terrain layers from R/04_terrain_whitebox.R (pre-Daniel 5 m DEM, Aris
#   Kastridis). Pertouli boundary (EPSG:2100), Aris Kastridis.
# - Method reference: Valkaniotis, S., Taftsoglou, M., Papathanassiou, G.,
#   Samara, D., Zei, C., & Chatzitheodosiou, T. (2024). Development of a
#   medicane-induced landslide inventory; case study of 2023 Cyclone Daniel,
#   central Greece. EUROENGEO 2024. https://doi.org/10.5592/CO/EUROENGEO.2024.163
#
# Outputs: data/sentinel2/composites/*.tif   (before/after RGB, change layers;
#                                             read by the verification app)
#          (pre_bands.tif, post_bands.tif = 2023 composites, 6 bands)
#          output/landslides/landslide_candidates.gpkg
#                 layers: scars (polygons), initiation (points)
#          output/landslides/landslide_candidates.csv
#          output/landslide_rgb_pre_post.png
#          output/landslide_seasonal_correction.png
#          output/landslide_candidates_map.png
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(terra)
library(sf)
library(here)

s2_dir      <- here("data", "sentinel2")
comp_dir    <- file.path(s2_dir, "composites")
terrain_dir <- here("data", "terrain")
ls_dir      <- here("output", "landslides")
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ls_dir,   recursive = TRUE, showWarnings = FALSE)

# Tunable parameters (all in one place)
pre_md          <- c("08-01", "09-03")   # month-day window, both years
post_md         <- c("09-08", "10-15")
event_year      <- 2023
control_year    <- 2022
scl_clear       <- c(4, 5, 6, 7, 11)
k_mad           <- 4        # threshold = median -/+ k_mad x MAD
dndvi_floor     <- -0.10    # excess dNDVI threshold is at most this
dred_floor      <-  0.10    # excess dRedND threshold is at least this
ndvi_pre_min    <- 0.40     # must have been vegetated before the storm
slope_min       <- 15       # degrees
min_px          <- 3        # minimum scar size, 10 m pixels (300 m2)
hand_max_m      <- 2        # valley floor = HAND <= this (channels >= 10 ha, set in R/04)

theme_nate <- theme_bw() +
  theme(axis.title = element_text(size = 14),
        axis.text  = element_text(size = 10))

# Inputs -----------------------------------------------------------------------
catalog <- read_csv(file.path(s2_dir, "scene_catalog.csv"), show_col_types = FALSE) %>%
  filter(download) %>%
  mutate(md = format(date, "%m-%d"))

pertouli   <- st_read(here("data", "DEM", "pertouli_DEM", "pertouli.shp"),
                      quiet = TRUE) %>% st_set_crs(2100)
boundary_v <- vect(pertouli)

dem5    <- rast(file.path(terrain_dir, "dem5.tif"))
slope5  <- rast(file.path(terrain_dir, "slope_deg.tif"))
d8_area <- rast(file.path(terrain_dir, "d8_area_m2.tif"))
hand5   <- rast(file.path(terrain_dir, "hand_m.tif"))

# Composites -------------------------------------------------------------------
load_scene <- function(file) {
  s     <- rast(file.path(s2_dir, file))
  clear <- s[["scl"]] %in% scl_clear
  mask(s[[c("blue", "green", "red", "nir", "swir16", "swir22")]], clear,
       maskvalues = FALSE) / 10000
}

composite <- function(yr, md_window) {
  files <- catalog %>%
    filter(year == yr, md >= md_window[1], md <= md_window[2]) %>%
    pull(file)
  message(sprintf("%d %s to %s: %d scenes", yr, md_window[1], md_window[2],
                  length(files)))
  stopifnot(length(files) >= 2)
  scenes <- map(files, load_scene)
  bands  <- names(scenes[[1]])
  out <- rast(map(bands, function(b) {
    median(rast(map(scenes, ~ .x[[b]])), na.rm = TRUE)
  }))
  names(out) <- bands
  out
}

ndvi <- function(s) {
  v <- (s$nir - s$red) / (s$nir + s$red)
  classify(v, cbind(c(-Inf, 1), c(-1, Inf), NA))   # drop values outside [-1, 1]
}

change <- function(yr) {
  pre  <- composite(yr, pre_md)
  post <- composite(yr, post_md)
  # Sanity check: surface reflectance must be (almost all) non-negative
  stopifnot(median(values(pre$red), na.rm = TRUE) > 0)
  list(pre = pre, post = post, ndvi_pre = ndvi(pre),
       dndvi = ndvi(post) - ndvi(pre),
       dred  = (post$red - pre$red) / (post$red + pre$red))
}

ev <- change(event_year)
ct <- change(control_year)

excess_dndvi <- ev$dndvi - ct$dndvi
excess_dred  <- ev$dred  - ct$dred

# Slope on the Sentinel-2 grid (WhiteboxTools 5 m slope averaged to 10 m)
slope <- resample(slope5, ev$pre, method = "average")

# Valley floor on the Sentinel-2 grid: min HAND of the 5 m cells in each pixel
hand10  <- resample(hand5, ev$pre, method = "min")
valley  <- hand10 <= hand_max_m

# Thresholds from the distribution inside the forest ---------------------------
in_forest <- function(r) {
  v <- values(mask(mask(r, boundary_v), valley, maskvalues = TRUE), mat = FALSE)
  v[is.finite(v)]
}
v_dndvi <- in_forest(excess_dndvi)
v_dred  <- in_forest(excess_dred)

thr_dndvi <- min(dndvi_floor, median(v_dndvi) - k_mad * mad(v_dndvi))
thr_dred  <- max(dred_floor,  median(v_dred)  + k_mad * mad(v_dred))

# Same rule on the 2023 change alone (test a)
v_raw_dndvi   <- in_forest(ev$dndvi)
v_raw_dred    <- in_forest(ev$dred)
thr_raw_dndvi <- min(dndvi_floor, median(v_raw_dndvi) - k_mad * mad(v_raw_dndvi))
thr_raw_dred  <- max(dred_floor,  median(v_raw_dred)  + k_mad * mad(v_raw_dred))
message(sprintf("2023-only thresholds: dNDVI %.3f, dRedND %.3f", thr_raw_dndvi, thr_raw_dred))

spread <- function(r) sprintf("median %.3f, MAD %.3f", median(in_forest(r)), mad(in_forest(r)))
message("dNDVI 2023: ", spread(ev$dndvi), " | 2022: ", spread(ct$dndvi),
        " | excess: ", spread(excess_dndvi), " -> threshold ", round(thr_dndvi, 3))
message("dRedND 2023: ", spread(ev$dred), " | 2022: ", spread(ct$dred),
        " | excess: ", spread(excess_dred), " -> threshold ", round(thr_dred, 3))

# Candidate pixels and scars ---------------------------------------------------
cand <- !valley &
        (ev$dndvi    <= thr_raw_dndvi) & (ev$dred    >= thr_raw_dred) &
        (excess_dndvi <= thr_dndvi)    & (excess_dred >= thr_dred) &
        (ev$ndvi_pre >= ndvi_pre_min) & (slope >= slope_min)
cand <- classify(cand, cbind(0, NA))

scar_id <- patches(cand, directions = 8)
keep    <- freq(scar_id) %>% as_tibble() %>% filter(count >= min_px) %>% pull(value)
scar_id <- mask(scar_id, scar_id %in% keep, maskvalues = FALSE)

scars <- as.polygons(scar_id) %>%
  st_as_sf() %>%
  rename(patch = 1) %>%
  mutate(
    area_m2     = as.numeric(st_area(geometry)),
    n_px        = round(area_m2 / 100),
    mean_excess_dndvi = terra::extract(excess_dndvi, vect(.), fun = mean, na.rm = TRUE)[, 2],
    mean_excess_dred  = terra::extract(excess_dred,  vect(.), fun = mean, na.rm = TRUE)[, 2],
    mean_slope  = terra::extract(slope, vect(.), fun = mean, na.rm = TRUE)[, 2],
    in_forest   = lengths(st_intersects(geometry, pertouli)) > 0
  )

# Initiation point: highest 5 m DEM cell inside each scar ----------------------
initiation <- terra::extract(dem5, vect(scars), xy = TRUE, ID = TRUE) %>%
  as_tibble() %>%
  rename(elev = 2) %>%
  filter(!is.na(elev)) %>%
  group_by(ID) %>%
  slice_max(elev, n = 1, with_ties = FALSE) %>%
  ungroup()

# D8 catchment area at the initiation point (for reference in the app)
initiation <- initiation %>%
  mutate(init_area_m2 = terra::extract(d8_area, as.matrix(select(., x, y)))[, 1])

# Stable ID from the initiation point (10 m grid), so verification records
# survive re-running this script with different settings
initiation <- initiation %>%
  mutate(cand_id = sprintf("E%d_N%d", round(x / 10) * 10, round(y / 10) * 10))

scars <- scars %>%
  mutate(ID = row_number()) %>%
  left_join(select(initiation, ID, cand_id, init_elev = elev,
                   init_x = x, init_y = y, init_area_m2), by = "ID") %>%
  select(cand_id, in_forest, area_m2, n_px, init_elev, init_area_m2,
         mean_excess_dndvi, mean_excess_dred, mean_slope, init_x, init_y)

initiation_sf <- scars %>%
  st_drop_geometry() %>%
  st_as_sf(coords = c("init_x", "init_y"), crs = 2100, remove = FALSE)

# Save -------------------------------------------------------------------------
gpkg <- file.path(ls_dir, "landslide_candidates.gpkg")
if (file.exists(gpkg)) file.remove(gpkg)
st_write(scars,         gpkg, layer = "scars",      quiet = TRUE)
st_write(initiation_sf, gpkg, layer = "initiation", quiet = TRUE)
write_csv(st_drop_geometry(scars), file.path(ls_dir, "landslide_candidates.csv"))

wr <- function(r, name, ...) writeRaster(r, file.path(comp_dir, name), overwrite = TRUE, ...)
wr(ev$pre,  "pre_bands.tif")    # all six bands: true and false colour in the app
wr(ev$post, "post_bands.tif")
wr(c(excess_dndvi, excess_dred), "excess_change.tif",
   names = c("excess_dNDVI", "excess_dRedND"))

# Figures ----------------------------------------------------------------------
bnd_df <- as_tibble(st_coordinates(pertouli))
km     <- function(x) x / 1000
map_scales <- list(
  coord_equal(expand = FALSE),
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3), labels = km),
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3), labels = km)
)

# 1. True colour before/after (2023)
rgb_df <- function(s, lims) {
  as.data.frame(s[[c("red", "green", "blue")]], xy = TRUE, na.rm = TRUE) %>%
    mutate(across(c(red, green, blue),
                  ~ pmin(pmax((.x - lims[1]) / diff(lims), 0), 1)),
           col = rgb(red, green, blue))
}
lims <- quantile(c(values(ev$pre[[c("red", "green", "blue")]])),
                 c(0.02, 0.98), na.rm = TRUE)

rgb_both <- bind_rows(
  rgb_df(ev$pre,  lims) %>% mutate(panel = sprintf("Before (%s to %s, 2023)", pre_md[1],  pre_md[2])),
  rgb_df(ev$post, lims) %>% mutate(panel = sprintf("After (%s to %s, 2023)",  post_md[1], post_md[2]))
) %>% mutate(panel = fct_inorder(panel))

p_rgb <- ggplot(rgb_both, aes(x, y)) +
  geom_raster(aes(fill = col)) +
  scale_fill_identity() +
  geom_path(data = bnd_df, aes(X, Y, group = L2), colour = "white", lwd = 0.5) +
  facet_wrap(~panel) +
  map_scales +
  labs(x = "Easting (km)", y = "Northing (km)",
       title = "Pertouli, Sentinel-2 true colour around Storm Daniel",
       caption = "Contains modified Copernicus Sentinel data 2023") +
  theme_nate

ggsave(here("output", "landslide_rgb_pre_post.png"), p_rgb,
       width = 10, height = 5, dpi = 300)

# 2. Seasonal correction: 2023 change, 2022 change, excess
dndvi_panels <- bind_rows(
  as.data.frame(ev$dndvi,      xy = TRUE, na.rm = TRUE) %>% rename(v = 3) %>% mutate(panel = "2023 (storm year)"),
  as.data.frame(ct$dndvi,      xy = TRUE, na.rm = TRUE) %>% rename(v = 3) %>% mutate(panel = "2022 (control year)"),
  as.data.frame(excess_dndvi,  xy = TRUE, na.rm = TRUE) %>% rename(v = 3) %>% mutate(panel = "Excess (2023 - 2022)")
) %>% mutate(panel = fct_inorder(panel))

dndvi_fill <- scale_fill_gradient2(low = "firebrick", mid = "grey95", high = "darkgreen",
                                   limits = c(-0.4, 0.4), oob = scales::squish,
                                   name = "dNDVI")

p_corr <- ggplot(dndvi_panels, aes(x, y, fill = v)) +
  geom_raster() +
  dndvi_fill +
  geom_path(data = bnd_df, aes(X, Y, group = L2), inherit.aes = FALSE,
            colour = "black", lwd = 0.4) +
  facet_wrap(~panel) +
  map_scales +
  labs(x = "Easting (km)", y = "Northing (km)",
       title = "NDVI change, late summer to early autumn",
       caption = "Contains modified Copernicus Sentinel data 2022-2023") +
  theme_nate

ggsave(here("output", "landslide_seasonal_correction.png"), p_corr,
       width = 13, height = 5, dpi = 300)

# 3. Candidates on excess dNDVI
excess_df <- as.data.frame(excess_dndvi, xy = TRUE, na.rm = TRUE) %>% rename(v = 3)

p_cand <- ggplot() +
  geom_raster(data = excess_df, aes(x, y, fill = v)) +
  dndvi_fill +
  geom_path(data = bnd_df, aes(X, Y, group = L2), colour = "black", lwd = 0.5) +
  geom_point(data = st_drop_geometry(initiation_sf),
             aes(init_x, init_y), shape = 21, fill = "gold",
             colour = "black", size = 1.8) +
  map_scales +
  labs(x = "Easting (km)", y = "Northing (km)",
       title = sprintf("Candidate landslides: %d (%d inside forest)",
                       nrow(scars), sum(scars$in_forest)),
       subtitle = sprintf(paste0("2023 change: dNDVI <= %.2f, dRedND >= %.2f. Excess over 2022: dNDVI <= %.2f, dRedND >= %.2f.\n",
                                 "Slope >= %d deg, >= %d px. Valley floor masked (HAND <= %g m, channels >= 10 ha)."),
                          thr_raw_dndvi, thr_raw_dred, thr_dndvi, thr_dred, slope_min, min_px, hand_max_m),
       caption = "Unverified candidates. Contains modified Copernicus Sentinel data 2022-2023") +
  theme_nate

ggsave(here("output", "landslide_candidates_map.png"), p_cand,
       width = 8, height = 7, dpi = 300)

scars %>%
  st_drop_geometry() %>%
  count(in_forest) %>%
  print()
