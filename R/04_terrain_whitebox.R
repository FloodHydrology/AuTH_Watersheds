#-------------------------------------------------------------------------------
# Title:   Terrain and flow-routing layers for Pertouli (WhiteboxTools)
# Purpose: Build the hydrologically conditioned DEM and the terrain metrics used
#          to (a) separate channel scour from hillslope landslides
#          (R/05_landslide_candidates.R) and (b) serve as regressors in the
#          landslide-initiation logistic regression (slope, plan curvature, TWI).
#
# DATA SOURCES ------------------------------------------------------------------
# - Pre-Storm Daniel 5 m DEM tiles for Pertouli (data/DEM/pertouli_DEM), from
#   Aris Kastridis (AUTh), Dec 2026. No embedded CRS; EGSA87 (EPSG:2100)
#   assigned. Exact acquisition year still to confirm with Aris.
#
# TOOLS -------------------------------------------------------------------------
# WhiteboxTools v2.4 (Lindsay 2016, Computers & Geosciences 95:75-84) via the
# `whitebox` R package:
#   BreachDepressionsLeastCost  - remove spurious pits/dams (e.g., road
#                                 embankments over culverts) so flow routes
#                                 through them (dist = 100 m max breach)
#   D8FlowAccumulation          - catchment area (m2)
#   ExtractStreams              - channel network = D8 catchment area >= 10 ha
#   ElevationAboveStream        - HAND (m above nearest channel); cells with
#                                 HAND <= 2 m are treated as valley floor and
#                                 masked out of the landslide candidates
#   DInfFlowAccumulation        - specific contributing area (m), for TWI
#                                 (D-infinity spreads flow on hillslopes, which
#                                 suits TWI better than single-direction D8)
#   Slope                       - degrees
#   PlanCurvature               - WhiteboxTools plan curvature (1/m; negative =
#                                 convergent / hollow, positive = divergent)
#   WetnessIndex                - TWI = ln(SCA / tan(slope))
# Slope and curvature are computed on the original (unbreached) DEM; flow
# accumulation and TWI on the breached DEM.
#
# NOTE: flow accumulation is computed over the full DEM extent (about 12.6 x
# 12.6 km), which is larger than the Sentinel-2 study box, so catchment areas
# near the box edges are less truncated. Catchments draining in from outside
# the DEM are still underestimated.
#
# Outputs (data/terrain/, EPSG:2100, 5 m):
#   dem5.tif, dem5_breached.tif, slope_deg.tif, plan_curv.tif, streams_10ha.tif,
#   hand_m.tif, d8_area_m2.tif, dinf_sca.tif, twi.tif
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(terra)
library(whitebox)
library(here)

terrain_dir <- here("data", "terrain")
dir.create(terrain_dir, recursive = TRUE, showWarnings = FALSE)
f <- function(name) file.path(terrain_dir, name)

wbt_options(verbose = FALSE)

channel_area_m2 <- 100000   # 10 ha channel-initiation threshold (Nate, 2026-12-17)

# Mosaic DEM tiles to one GeoTIFF (WhiteboxTools needs a file on disk) ----------
dem_tiles <- list.files(here("data", "DEM", "pertouli_DEM"),
                        pattern = "[.]img[.]tif$", full.names = TRUE)
dem <- vrt(dem_tiles)
crs(dem) <- "EPSG:2100"
dem <- classify(dem, cbind(-Inf, 0, NA), include.lowest = TRUE)   # zero fill -> NA
writeRaster(dem, f("dem5.tif"), overwrite = TRUE, NAflag = -9999,
            datatype = "FLT4S", gdal = "COMPRESS=DEFLATE")

# Hydrological conditioning and flow routing -----------------------------------
wbt_breach_depressions_least_cost(dem = f("dem5.tif"),
                                  output = f("dem5_breached.tif"),
                                  dist = 20, fill = TRUE)   # 20 cells = 100 m

wbt_d8_flow_accumulation(input = f("dem5_breached.tif"),
                         output = f("d8_area_m2.tif"),
                         out_type = "catchment area")

# Channel network and HAND (height above nearest drainage), used to mask the
# valley floor (channel scour and deposition) out of the landslide candidates
wbt_extract_streams(flow_accum = f("d8_area_m2.tif"),
                    output = f("streams_10ha.tif"),
                    threshold = channel_area_m2, zero_background = TRUE)

wbt_elevation_above_stream(dem = f("dem5_breached.tif"),
                           streams = f("streams_10ha.tif"),
                           output = f("hand_m.tif"))

wbt_d_inf_flow_accumulation(input = f("dem5_breached.tif"),
                            output = f("dinf_sca.tif"),
                            out_type = "Specific Contributing Area")

# Local terrain metrics --------------------------------------------------------
wbt_slope(dem = f("dem5.tif"), output = f("slope_deg.tif"), units = "degrees")
wbt_plan_curvature(dem = f("dem5.tif"), output = f("plan_curv.tif"))
wbt_wetness_index(sca = f("dinf_sca.tif"), slope = f("slope_deg.tif"),
                  output = f("twi.tif"))

# WhiteboxTools writes no CRS for some outputs; make sure all carry EPSG:2100 ---
for (nm in c("dem5_breached.tif", "d8_area_m2.tif", "dinf_sca.tif",
             "streams_10ha.tif", "hand_m.tif",
             "slope_deg.tif", "plan_curv.tif", "twi.tif")) {
  r <- rast(f(nm))
  if (crs(r) == "") {
    crs(r) <- "EPSG:2100"
    tmp <- f(paste0("tmp_", nm))
    writeRaster(r, tmp, overwrite = TRUE)
    rm(r); gc()
    file.rename(tmp, f(nm))
  }
}

# Quick summary ----------------------------------------------------------------
layers <- rast(f(c("slope_deg.tif", "plan_curv.tif", "d8_area_m2.tif", "twi.tif", "hand_m.tif")))
names(layers) <- c("slope_deg", "plan_curv", "d8_area_m2", "twi", "hand_m")
print(global(layers, quantile, probs = c(0.01, 0.5, 0.99), na.rm = TRUE))
