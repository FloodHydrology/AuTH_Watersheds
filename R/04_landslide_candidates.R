#-------------------------------------------------------------------------------
# Title:   Candidate Storm Daniel landslides at Pertouli from Sentinel-2
# Purpose: Flag candidate landslide scars by comparing cloud-free Sentinel-2
#          composites from before and after Storm Daniel (Sept 4-7, 2023).
#          Then take each scar's highest point on the pre-Daniel DEM as its
#          initiation point.
#
#          THESE ARE CANDIDATES, NOT A LANDSLIDE INVENTORY. Every polygon must be
#          checked visually (e.g., in QGIS against the before/after true-colour
#          composites written below) before it goes into the regression.
#          Expected false positives: logging, road works, river-bed scour and
#          debris-flood deposits, residual cloud shadow.
#
# METHOD (follows Valkaniotis et al. 2024 and Aris Kastridis's NDVI approach) ---
# 1. Mask cloud, shadow and nodata in every scene using the scene
#    classification layer (SCL).
# 2. Pre composite = per-pixel median of clear scenes, Aug 1 - Sept 3, 2023.
#    Post composite = per-pixel median of clear scenes, Sept 8 - Oct 15, 2023.
#    (Late-summer windows on both sides, to limit seasonal change.)
# 3. Change indices:
#      dNDVI  = NDVI_post - NDVI_pre             (vegetation loss is negative)
#      dRedND = (red_post - red_pre) / (red_post + red_pre)
#               (Valkaniotis et al. 2024 red-band normalized difference;
#                fresh bare soil and rock is positive)
# 4. Candidate pixel = dNDVI below its threshold AND dRedND above its
#    threshold AND was vegetated before (NDVI_pre >= 0.4) AND slope >= 15 deg.
#    Thresholds come from the forest-wide distribution (median -/+ k x MAD),
#    with fixed floors, so they can be tuned in one place.
# 5. Join touching candidate pixels (8-neighbour) into scars; drop scars
#    smaller than min_px pixels.
# 6. Initiation point = the highest 5 m DEM cell inside each scar.
#
# DATA SOURCES ------------------------------------------------------------------
# - Sentinel-2 L2A scenes from R/03_sentinel2_download.R (Contains modified
#   Copernicus Sentinel data 2023; Earth Search / AWS Open Data).
# - Pre-Daniel 5 m DEM and Pertouli boundary (EPSG:2100), from Aris Kastridis.
# - Method reference: Valkaniotis, S., Taftsoglou, M., Papathanassiou, G.,
#   Samara, D., Zei, C., & Chatzitheodosiou, T. (2024). Development of a
#   medicane-induced landslide inventory; case study of 2023 Cyclone Daniel,
#   central Greece. EUROENGEO 2024. https://doi.org/10.5592/CO/EUROENGEO.2024.163
#
# Outputs: data/sentinel2/composites/*.tif        (for visual checking in QGIS)
#          output/landslides/landslide_candidates.gpkg
#                 layers: scars (polygons), initiation (points)
#          output/landslides/landslide_candidates.csv
#          output/landslide_rgb_pre_post.png
#          output/landslide_candidates_map.png
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(terra)
library(sf)
library(here)

s2_dir   <- here("data", "sentinel2")
comp_dir <- file.path(s2_dir, "composites")
ls_dir   <- here("output", "landslides")
dir.create(comp_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(ls_dir,   recursive = TRUE, showWarnings = FALSE)

# Tunable parameters (all in one place)
pre_window  <- as.Date(c("2023-08-01", "2023-09-03"))
post_window <- as.Date(c("2023-09-08", "2023-10-15"))
scl_clear   <- c(4, 5, 6, 7, 11)
k_mad       <- 4        # threshold = median -/+ k_mad x MAD
dndvi_floor <- -0.10    # dNDVI threshold is at most this
dred_floor  <-  0.10    # dRedND threshold is at least this
ndvi_pre_min <- 0.40    # must have been vegetated before the storm
slope_min   <- 15       # degrees
min_px      <- 2        # minimum scar size, 10 m pixels (200 m2)

theme_nate <- theme_bw() +
  theme(axis.title = element_text(size = 14),
        axis.text  = element_text(size = 10))

# Inputs -----------------------------------------------------------------------
catalog <- read_csv(file.path(s2_dir, "scene_catalog.csv"), show_col_types = FALSE) %>%
  filter(download)

pertouli   <- st_read(here("data", "DEM", "pertouli_DEM", "pertouli.shp"),
                      quiet = TRUE) %>% st_set_crs(2100)
boundary_v <- vect(pertouli)

dem_tiles <- list.files(here("data", "DEM", "pertouli_DEM"),
                        pattern = "[.]img[.]tif$", full.names = TRUE)
dem5 <- vrt(dem_tiles)
crs(dem5) <- "EPSG:2100"
dem5 <- classify(dem5, cbind(-Inf, 0, NA), include.lowest = TRUE)

# Load scenes, mask cloud, build composites ------------------------------------
load_scene <- function(file) {
  s     <- rast(file.path(s2_dir, file))
  clear <- s[["scl"]] %in% scl_clear
  mask(s[[c("blue", "green", "red", "nir", "swir16", "swir22")]], clear,
       maskvalues = FALSE) / 10000
}

composite <- function(window) {
  files <- catalog %>%
    filter(date >= window[1], date <= window[2]) %>%
    pull(file)
  message(sprintf("%s to %s: %d scenes", window[1], window[2], length(files)))
  scenes <- map(files, load_scene)
  bands  <- names(scenes[[1]])
  out <- rast(map(bands, function(b) {
    median(rast(map(scenes, ~ .x[[b]])), na.rm = TRUE)
  }))
  names(out) <- bands
  out
}

pre  <- composite(pre_window)
post <- composite(post_window)

# Sanity check: surface reflectance must be (almost all) non-negative
stopifnot(median(values(pre$red), na.rm = TRUE) > 0)

ndvi <- function(s) {
  v <- (s$nir - s$red) / (s$nir + s$red)
  classify(v, cbind(c(-Inf, 1), c(-1, Inf), NA))   # drop values outside [-1, 1]
}
ndvi_pre  <- ndvi(pre)
ndvi_post <- ndvi(post)
dndvi     <- ndvi_post - ndvi_pre
dred      <- (post$red - pre$red) / (post$red + pre$red)

# Terrain on the Sentinel-2 grid (5 m DEM averaged to 10 m)
dem10 <- resample(dem5, pre, method = "average")
slope <- terrain(dem10, "slope", unit = "degrees")

# Thresholds from the distribution inside the forest ---------------------------
in_forest <- function(r) {
  v <- values(mask(r, boundary_v), mat = FALSE)
  v[is.finite(v)]
}
v_dndvi <- in_forest(dndvi)
v_dred  <- in_forest(dred)

thr_dndvi <- min(dndvi_floor, median(v_dndvi) - k_mad * mad(v_dndvi))
thr_dred  <- max(dred_floor,  median(v_dred)  + k_mad * mad(v_dred))

message(sprintf("dNDVI: median %.3f, MAD %.3f -> threshold %.3f",
                median(v_dndvi), mad(v_dndvi), thr_dndvi))
message(sprintf("dRedND: median %.3f, MAD %.3f -> threshold %.3f",
                median(v_dred), mad(v_dred), thr_dred))

# Candidate pixels and scars ---------------------------------------------------
cand <- (dndvi <= thr_dndvi) & (dred >= thr_dred) &
        (ndvi_pre >= ndvi_pre_min) & (slope >= slope_min)
cand <- classify(cand, cbind(0, NA))

scar_id <- patches(cand, directions = 8)
px      <- freq(scar_id) %>% as_tibble() %>% filter(count >= min_px)
scar_id <- classify(scar_id, cbind(setdiff(unique(values(scar_id, na.rm = TRUE)),
                                           px$value), NA))

scars <- as.polygons(scar_id) %>%
  st_as_sf() %>%
  rename(scar = 1) %>%
  mutate(
    area_m2    = as.numeric(st_area(geometry)),
    n_px       = round(area_m2 / 100),
    mean_dndvi = terra::extract(dndvi, vect(.), fun = mean, na.rm = TRUE)[, 2],
    mean_dred  = terra::extract(dred,  vect(.), fun = mean, na.rm = TRUE)[, 2],
    mean_slope = terra::extract(slope, vect(.), fun = mean, na.rm = TRUE)[, 2],
    in_forest  = lengths(st_intersects(geometry, pertouli)) > 0
  )

# Initiation point: highest 5 m DEM cell inside each scar
initiation <- terra::extract(dem5, vect(scars), xy = TRUE, ID = TRUE) %>%
  as_tibble() %>%
  rename(elev = 2) %>%
  filter(!is.na(elev)) %>%
  group_by(ID) %>%
  slice_max(elev, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(scar = scars$scar[ID]) %>%
  select(scar, elev, x, y) %>%
  st_as_sf(coords = c("x", "y"), crs = 2100)

scars <- scars %>%
  left_join(st_drop_geometry(initiation) %>% rename(init_elev = elev), by = "scar")

# Save -------------------------------------------------------------------------
gpkg <- file.path(ls_dir, "landslide_candidates.gpkg")
if (file.exists(gpkg)) file.remove(gpkg)
st_write(scars,      gpkg, layer = "scars",      quiet = TRUE)
st_write(initiation, gpkg, layer = "initiation", quiet = TRUE)
write_csv(st_drop_geometry(scars), file.path(ls_dir, "landslide_candidates.csv"))

writeRaster(pre[[c("red", "green", "blue")]],  file.path(comp_dir, "pre_rgb.tif"),  overwrite = TRUE)
writeRaster(post[[c("red", "green", "blue")]], file.path(comp_dir, "post_rgb.tif"), overwrite = TRUE)
writeRaster(c(dndvi, dred), file.path(comp_dir, "change_dndvi_dredND.tif"),
            names = c("dNDVI", "dRedND"), overwrite = TRUE)

# Figures ----------------------------------------------------------------------
# True-colour helper: 2-98% stretch shared by both dates
rgb_df <- function(s, lims) {
  as.data.frame(s[[c("red", "green", "blue")]], xy = TRUE, na.rm = TRUE) %>%
    mutate(across(c(red, green, blue),
                  ~ pmin(pmax((.x - lims[1]) / diff(lims), 0), 1)),
           col = rgb(red, green, blue))
}
lims <- quantile(c(values(pre[[c("red", "green", "blue")]])),
                 c(0.02, 0.98), na.rm = TRUE)

bnd_df <- as_tibble(st_coordinates(pertouli))
km     <- function(x) x / 1000
map_scales <- list(
  coord_equal(expand = FALSE),
  scale_x_continuous(breaks = scales::breaks_pretty(n = 3), labels = km),
  scale_y_continuous(breaks = scales::breaks_pretty(n = 3), labels = km)
)

rgb_both <- bind_rows(
  rgb_df(pre,  lims) %>% mutate(panel = sprintf("Before (%s to %s)", pre_window[1],  pre_window[2])),
  rgb_df(post, lims) %>% mutate(panel = sprintf("After (%s to %s)",  post_window[1], post_window[2]))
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

dndvi_df <- as.data.frame(dndvi, xy = TRUE, na.rm = TRUE) %>% rename(dndvi = 3)
init_df  <- as_tibble(st_coordinates(initiation))

p_cand <- ggplot() +
  geom_raster(data = dndvi_df, aes(x, y, fill = dndvi)) +
  scale_fill_gradient2(low = "firebrick", mid = "grey95", high = "darkgreen",
                       limits = c(-0.4, 0.4), oob = scales::squish,
                       name = "dNDVI") +
  geom_path(data = bnd_df, aes(X, Y, group = L2), colour = "black", lwd = 0.5) +
  geom_point(data = init_df, aes(X, Y), shape = 21, fill = "gold",
             colour = "black", size = 1.6) +
  map_scales +
  labs(x = "Easting (km)", y = "Northing (km)",
       title = sprintf("Candidate landslide scars: %d (%d inside forest)",
                       nrow(scars), sum(scars$in_forest)),
       subtitle = sprintf("Points: initiation (highest DEM cell). dNDVI <= %.2f, dRedND >= %.2f, slope >= %d deg, >= %d px",
                          thr_dndvi, thr_dred, slope_min, min_px),
       caption = "Unverified candidates. Contains modified Copernicus Sentinel data 2023") +
  theme_nate

ggsave(here("output", "landslide_candidates_map.png"), p_cand,
       width = 8, height = 7, dpi = 300)

scars %>%
  st_drop_geometry() %>%
  summarise(n = n(), n_in_forest = sum(in_forest),
            median_area_m2 = median(area_m2), max_area_m2 = max(area_m2)) %>%
  print()
