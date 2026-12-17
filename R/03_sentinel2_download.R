#-------------------------------------------------------------------------------
# Title:   Download Sentinel-2 imagery around Storm Daniel for Pertouli
# Purpose: Get every Sentinel-2 L2A scene over Pertouli from mid-July to
#          mid-November in 2023 (Storm Daniel: Sept 4-7, 2023) and in the
#          storm-free control year 2022. Clip each to the
#          forest boundary plus a 1 km buffer, reproject to EGSA87, and save as
#          GeoTIFF for landslide mapping (R/05_landslide_candidates.R).
#
# DATA SOURCES ------------------------------------------------------------------
# 1. Copernicus Sentinel-2 Level-2A surface reflectance (ESA), modified
#    Copernicus Sentinel data 2022-2023. Accessed as cloud-optimized GeoTIFFs from
#    the Earth Search STAC catalog (Element 84, AWS Open Data):
#      catalog:    https://earth-search.aws.element84.com/v1
#      collection: sentinel-2-l2a
#    No account needed. License: Copernicus open data license
#    (free use, attribution "Contains modified Copernicus Sentinel data 2022-2023").
#    All scenes are MGRS tile 34SEJ; processing baseline is saved per scene.
# 2. Pertouli University Forest boundary (pertouli.shp, EPSG:2100), from
#    Aris Kastridis (AUTh), Dec 2026.
#
# PROCESSING NOTES ---------------------------------------------------------------
# - Reflectance = DN * 1e-4. The STAC metadata also lists an offset of -0.1
#   (processing baseline >= 04.00), but these COGs have ALREADY had it
#   removed: applying it gave negative reflectance for most pixels (median
#   forest red -0.075). Without it, forest red ~0.025 and NIR ~0.27, as
#   expected. So the offset is NOT applied. Stored as integer
#   reflectance x 10000 to save space.
# - Bands kept: blue (B02), green (B03), red (B04), NIR (B08) at 10 m; SWIR
#   (B11, B12) at 20 m, resampled to 10 m; scene classification (SCL, 20 m,
#   nearest neighbour) for cloud masking.
# - Grid: EPSG:2100, 10 m, the boundary's bounding box plus 1 km. Bilinear
#   resampling for reflectance (one resampling step, from UTM 34N).
# - Only scenes at least 80% clear inside the forest boundary are downloaded
#   in full. Clear = SCL vegetation (4), bare soil (5), water (6),
#   unclassified (7) or snow (11). The clear fraction of every scene is saved
#   in the catalog CSV.
#
# Outputs: data/sentinel2/S2_<date>_<id>.tif   (7 layers, integer x 10000)
#          data/sentinel2/scene_catalog.csv
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(terra)
library(sf)
library(rstac)
library(here)

out_dir <- here("data", "sentinel2")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Event year (2023) and a storm-free control year (2022) over the same calendar
# window. The control year measures normal late-summer change (phenology, lower
# sun angle, deeper terrain shadow) so it can be removed from the 2023 change.
date_ranges <- c(event   = "2023-07-15T00:00:00Z/2023-11-15T00:00:00Z",
                 control = "2022-07-15T00:00:00Z/2022-11-15T00:00:00Z")
min_clear   <- 0.80
bands       <- c(blue = "blue", green = "green", red = "red", nir = "nir",
                 swir16 = "swir16", swir22 = "swir22")
scl_clear   <- c(4, 5, 6, 7, 11)

# Make GDAL read remote COGs efficiently
setGDALconfig("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR")
setGDALconfig("AWS_NO_SIGN_REQUEST", "YES")

# Area of interest -------------------------------------------------------------
pertouli <- st_read(here("data", "DEM", "pertouli_DEM", "pertouli.shp"),
                    quiet = TRUE) %>%
  st_set_crs(2100)

aoi_bbox <- pertouli %>% st_buffer(1000) %>% st_bbox()

# Target grid: EPSG:2100, 10 m, snapped to whole 10 m coordinates
template <- rast(
  xmin = floor(aoi_bbox["xmin"] / 10) * 10, xmax = ceiling(aoi_bbox["xmax"] / 10) * 10,
  ymin = floor(aoi_bbox["ymin"] / 10) * 10, ymax = ceiling(aoi_bbox["ymax"] / 10) * 10,
  resolution = 10, crs = "EPSG:2100"
)
boundary_v <- vect(pertouli)

# Search the catalog -----------------------------------------------------------
search_bbox <- pertouli %>% st_buffer(1000) %>% st_transform(4326) %>% st_bbox()

search_year <- function(range) {
  stac("https://earth-search.aws.element84.com/v1") %>%
    stac_search(collections = "sentinel-2-l2a",
                bbox        = as.numeric(search_bbox),
                datetime    = range,
                limit       = 200) %>%
    post_request() %>%
    items_fetch()
}
items <- list(features = unlist(map(unname(date_ranges), ~ search_year(.x)$features),
                                recursive = FALSE))

# Helper: read one asset, crop in its native UTM grid, reproject to template
read_asset <- function(feature, asset, method) {
  href <- feature$assets[[asset]]$href
  r    <- rast(paste0("/vsicurl/", href))
  crop_box <- project(ext(template), crs(template), crs(r)) # template extent in UTM
  r <- crop(r, crop_box + 200, snap = "out")
  project(r, template, method = method)
}

# Pass 1: clear fraction inside the boundary for every scene -------------------
catalog <- map_dfr(items$features, function(f) {
  scl   <- read_asset(f, "scl", "near")
  inside <- mask(scl, boundary_v)
  v     <- values(inside, mat = FALSE)
  v     <- v[!is.na(v)]
  tibble(
    id          = f$id,
    datetime    = f$properties$datetime,
    date        = as.Date(substr(f$properties$datetime, 1, 10)),
    baseline    = f$properties$`s2:processing_baseline`,
    tile_cloud  = f$properties$`eo:cloud_cover`,
    clear_frac  = mean(v %in% scl_clear),
    nodata_frac = mean(v == 0)
  )
}) %>%
  arrange(date) %>%
  # Sept 8 appears twice (reprocessed granule "_1"); keep the clearer copy
  group_by(date) %>%
  slice_max(clear_frac, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  mutate(year   = as.integer(year(date)),
         role   = if_else(year == 2023, "event", "control"),
         # Same calendar split in both years (storm: Sept 4-7)
         md     = format(date, "%m-%d"),
         period = case_when(md <  "09-04" ~ "pre",
                            md <= "09-07" ~ "storm",
                            TRUE          ~ "post"),
         download = clear_frac >= min_clear & period != "storm") %>%
  select(-md)

# Pass 2: download bands for clear scenes ---------------------------------------
catalog$file <- NA_character_

for (i in which(catalog$download)) {
  f    <- items$features[[which(sapply(items$features, `[[`, "id") == catalog$id[i])]]
  file <- file.path(out_dir, sprintf("S2_%s_%s.tif", catalog$date[i], catalog$id[i]))
  catalog$file[i] <- basename(file)
  if (file.exists(file)) next

  refl <- map(names(bands), function(b) {
    rb    <- f$assets[[bands[[b]]]]$`raster:bands`[[1]]
    r     <- read_asset(f, bands[[b]], "bilinear")
    r[r == 0] <- NA                                  # 0 = nodata
    round(r * rb$scale * 10000)                      # reflectance x 10000 (no offset; see header)
  })
  scl <- read_asset(f, "scl", "near")

  s <- rast(c(refl, list(scl)))
  names(s) <- c(names(bands), "scl")
  writeRaster(s, file, datatype = "INT2S", overwrite = TRUE,
              gdal = c("COMPRESS=DEFLATE", "PREDICTOR=2"))
  message("Saved ", basename(file))
}

write_csv(catalog, file.path(out_dir, "scene_catalog.csv"))

catalog %>%
  select(date, role, period, baseline, clear_frac, download) %>%
  print(n = Inf)
