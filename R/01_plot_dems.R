#-------------------------------------------------------------------------------
# Title:   Plot DEMs for the AUTh university forests (Pertouli & Taxiarchis)
# Purpose: Mosaic the 5 m DEM tiles for each site and map elevation with the
#          forest boundary overlaid.
# Inputs:  data/DEM/<site>_DEM/*.img.tif  (5 m tiles, Greek Grid / EPSG:2100)
#          data/DEM/<site>_DEM/<site>.shp (forest boundary polyline)
# Outputs: output/dem_<site>.png
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(terra)
library(sf)
library(here)

dir.create(here("output"), showWarnings = FALSE)

# Function to mosaic tiles, read boundary, and plot ----------------------------
plot_dem <- function(site, site_label) {

  site_dir <- here("data", "DEM", paste0(site, "_DEM"))

  # Mosaic tiles (virtual raster avoids writing an intermediate file)
  tiles <- list.files(site_dir, pattern = "\\.img\\.tif$", full.names = TRUE)
  dem   <- vrt(tiles)
  crs(dem) <- "EPSG:2100"

  # Taxiarchis tiles contain a handful of 0 m fill cells; treat as missing
  dem <- classify(dem, cbind(-Inf, 0, NA), include.lowest = TRUE)

  # Forest boundary
  bnd <- st_read(file.path(site_dir, paste0(site, ".shp")), quiet = TRUE) %>%
    st_set_crs(2100)
  bnd_df <- as_tibble(st_coordinates(bnd))

  # Aggregate to 10 m for plotting only (full 5 m is ~6M cells per site)
  dem_df <- dem %>%
    aggregate(fact = 2, fun = "mean") %>%
    as.data.frame(xy = TRUE, na.rm = TRUE) %>%
    rename(elev = 3)

  # Plot
  p <- ggplot() +
    geom_raster(data = dem_df, aes(x = x, y = y, fill = elev)) +
    geom_path(data = bnd_df, aes(x = X, y = Y, group = L2),
              colour = "black", lwd = 0.75) +
    scale_fill_viridis_c(option = "mako", name = "Elevation\n(m)") +
    # Plain Cartesian coords: data are already projected (EPSG:2100)
    coord_equal(expand = FALSE) +
    scale_x_continuous(breaks = scales::breaks_pretty(n = 3),
                       labels = function(x) x / 1000) +
    scale_y_continuous(breaks = scales::breaks_pretty(n = 3),
                       labels = function(x) x / 1000) +
    labs(x = "Easting (km)", y = "Northing (km)", title = site_label) +
    theme_bw() +
    theme(
      axis.title   = element_text(size = 14),
      axis.text    = element_text(size = 10),
      axis.text.y  = element_text(angle = 90, hjust = 0.5)
    )

  ggsave(here("output", paste0("dem_", site, ".png")), p,
         width = 7, height = 6, dpi = 300)

  p
}

# Run --------------------------------------------------------------------------
plot_dem("pertouli",   "Pertouli University Forest (5 m DEM)")
plot_dem("taxiarchis", "Taxiarchis University Forest (5 m DEM)")
