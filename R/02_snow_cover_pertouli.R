#-------------------------------------------------------------------------------
# Title:   Snow cover and melt timing for the Pertouli area (snowMapper)
# Purpose: Plot the monthly snow-cover time series and an annual melt-timing
#          index for the snowMapper massif that contains Pertouli.
#
# DATA SOURCES ------------------------------------------------------------------
# 1. snowMapper monthly fractional snow cover (FSC), Greek mountains, 1984-2025
#    Alexopoulos, K., Willis, I., Pritchard, H., Kyros, G., Kotroni, V., &
#    Lagouvardos, K. (2026). Monthly Fractional Snow Cover aggregates over the
#    Greek mountains reconstructed with snowMapper (v1) [Data set]. Zenodo.
#    https://doi.org/10.5281/zenodo.19335252   License: CC BY 4.0
#    File: monthly_aggregates_snow_cover_greece_gmba_1984_2025.csv
#          (MD5 b52945c4fbd25aa6124c7f943a90999d; downloaded 2026-12-15)
#    Paper: Alexopoulos et al. (2026) Greek mountain snow cover halved in past
#           four decades due to regional warming. The Cryosphere 20, 2209-2236.
#           https://doi.org/10.5194/tc-20-2209-2026
#    Massif polygons in the file come from GMBA Mountain Inventory v2
#    (https://doi.org/10.48601/earthenv-t9k2-1407).
# 2. Pertouli University Forest boundary (pertouli.shp, EGSA87 / EPSG:2100)
#    Provided by Aris Kastridis (AUTh), Dec 2026. The shapefile's .prj is
#    Greek Grid; the DEM tiles lacked a CRS (see R/01_plot_dems.R).
#
# IMPORTANT CAVEATS -------------------------------------------------------------
# - The public snowMapper release is MONTHLY and aggregated over whole GMBA
#   massifs. The daily 100 m maps described in the paper are not published.
# - Pertouli sits in the "Mt. Tzoumerka" massif polygon (1,648 km2); ~2,250 ha
#   of the 3,289 ha forest overlaps it. The series therefore describes the
#   massif, NOT the Pertouli catchment.
# - Only Nov-May are reported. fsc_corrected is the authors' bias-corrected
#   FSC; months failing their representativeness screen (RI < 0.015) are NA
#   and are left out (not filled).
# - Melt timing is a DERIVED index (not in the dataset): the date when FSC first
#   drops below 50% of that season's peak, linearly interpolated between
#   mid-month values. With monthly data its precision is ~weeks, not days.
#   Seasons where the crossing spans a missing month are set to NA.
#
# Outputs: output/snow_fsc_monthly_tzoumerka.png
#          output/snow_melt_timing_tzoumerka.png
#          output/snow_massif_map.png
#-------------------------------------------------------------------------------

# Setup ------------------------------------------------------------------------
library(tidyverse)
library(sf)
library(here)

dir.create(here("output"), showWarnings = FALSE)

massif_name <- "Mt. Tzoumerka"

# Shared plot theme (Nate's defaults)
theme_nate <- theme_bw() +
  theme(axis.title = element_text(size = 14),
        axis.text  = element_text(size = 10))

# Download snowMapper data if missing ------------------------------------------
sm_dir  <- here("data", "snowmapper")
sm_file <- file.path(sm_dir,
                     "monthly_aggregates_snow_cover_greece_gmba_1984_2025.csv")
sm_url  <- paste0("https://zenodo.org/records/19335252/files/",
                  basename(sm_file), "?download=1")

if (!file.exists(sm_file)) {
  dir.create(sm_dir, recursive = TRUE, showWarnings = FALSE)
  download.file(sm_url, sm_file, mode = "wb")
}
stopifnot(unname(tools::md5sum(sm_file)) == "b52945c4fbd25aa6124c7f943a90999d")

# Read data --------------------------------------------------------------------
sm <- read_csv(sm_file, show_col_types = FALSE)

# Massif polygons (repeated on every row; keep one per massif)
massifs <- sm %>%
  distinct(GMBA_V2_ID, MapName, area_km2, geometry) %>%
  st_as_sf(wkt = "geometry", crs = 4326) %>%
  st_transform(2100)

pertouli <- st_read(here("data", "DEM", "pertouli_DEM", "pertouli.shp"),
                    quiet = TRUE) %>%
  st_set_crs(2100)

# Monthly series for the massif containing Pertouli ----------------------------
# Snow year = calendar year of Jan-May (Nov-Dec belong to the following year)
fsc <- sm %>%
  filter(MapName == massif_name) %>%
  select(month, year, fsc_corrected) %>%
  mutate(
    month     = as.integer(month),
    year      = as.integer(year),
    date      = make_date(year, month, 15),            # mid-month
    snow_year = if_else(month >= 11, year + 1L, year)
  ) %>%
  arrange(date)

# Melt-timing index: date FSC drops below half of the seasonal peak ------------
melt_index <- function(df) {
  df <- df %>% filter(!is.na(fsc_corrected)) %>% arrange(date)
  if (nrow(df) < 3) return(tibble(peak_fsc = NA_real_, melt_date = as.Date(NA)))

  i_pk   <- which.max(df$fsc_corrected)
  half   <- df$fsc_corrected[i_pk] / 2
  after  <- which(seq_len(nrow(df)) > i_pk & df$fsc_corrected < half)
  if (length(after) == 0) {
    return(tibble(peak_fsc = df$fsc_corrected[i_pk], melt_date = as.Date(NA)))
  }
  i1 <- after[1]; i0 <- i1 - 1

  # Require consecutive months so we don't interpolate across a gap
  gap <- interval(df$date[i0], df$date[i1]) %/% months(1)
  if (gap > 1) {
    return(tibble(peak_fsc = df$fsc_corrected[i_pk], melt_date = as.Date(NA)))
  }

  # Linear interpolation between the two mid-month points
  f0 <- df$fsc_corrected[i0]; f1 <- df$fsc_corrected[i1]
  frac <- (f0 - half) / (f0 - f1)
  tibble(
    peak_fsc  = df$fsc_corrected[i_pk],
    melt_date = df$date[i0] + round(frac * as.numeric(df$date[i1] - df$date[i0]))
  )
}

melt <- fsc %>%
  group_by(snow_year) %>%
  group_modify(~ melt_index(.x)) %>%
  ungroup() %>%
  mutate(melt_doy = yday(melt_date))

# Trend tests: Mann-Kendall (Kendall's tau) + Sen's slope ----------------------
sen_trend <- function(x, y) {
  ok <- !is.na(x) & !is.na(y); x <- x[ok]; y <- y[ok]
  pr    <- combn(seq_along(x), 2)
  slope <- median((y[pr[2, ]] - y[pr[1, ]]) / (x[pr[2, ]] - x[pr[1, ]]))
  mk    <- cor.test(x, y, method = "kendall", exact = FALSE)
  list(slope = slope, intercept = median(y - slope * x),
       tau = unname(mk$estimate), p = mk$p.value, n = length(x))
}

trend_label <- function(tr, units) {
  sprintf("Sen's slope = %s %s/decade; Mann-Kendall tau = %.2f, p = %.2f (n = %d)%s",
          trimws(formatC(10 * tr$slope, format = "fg", digits = 2)), units,
          tr$tau, tr$p, tr$n, if_else(tr$p < 0.05, "", ", n.s."))
}

# Peak (maximum monthly) FSC per snow year, plotted at Feb 1
peak     <- melt %>% mutate(date = make_date(snow_year, 2, 1))
tr_peak  <- sen_trend(peak$snow_year, peak$peak_fsc)
tr_melt  <- sen_trend(melt$snow_year, melt$melt_doy)

peak_line <- tibble(snow_year = range(peak$snow_year)) %>%
  mutate(date = make_date(snow_year, 2, 1),
         fit  = tr_peak$intercept + tr_peak$slope * snow_year)
melt_line <- tibble(snow_year = range(melt$snow_year[!is.na(melt$melt_doy)])) %>%
  mutate(fit = tr_melt$intercept + tr_melt$slope * snow_year)

# Figure 1: monthly FSC time series --------------------------------------------
p_fsc <- ggplot(fsc, aes(x = date, y = fsc_corrected, group = snow_year)) +
  geom_line(colour = "steelblue", lwd = 0.75) +
  geom_point(data = peak, aes(x = date, y = peak_fsc), inherit.aes = FALSE,
             colour = "grey20", size = 1.2) +
  geom_line(data = peak_line, aes(x = date, y = fit), inherit.aes = FALSE,
            colour = "grey20", linetype = "dashed", lwd = 0.75) +
  scale_x_date(date_breaks = "10 years", date_labels = "%Y") +
  scale_y_continuous(limits = c(0, 1)) +
  labs(x = NULL,
       y = "Fractional snow cover (-)",
       title = paste0(massif_name, " massif, monthly snow cover (Nov-May)"),
       subtitle = paste0("Points: seasonal peak. Dashed: trend in peak.\n",
                         trend_label(tr_peak, "FSC")),
       caption = "Data: snowMapper, Alexopoulos et al. (2026), doi:10.5281/zenodo.19335252") +
  theme_nate

ggsave(here("output", "snow_fsc_monthly_tzoumerka.png"), p_fsc,
       width = 8, height = 4, dpi = 300)

# Figure 2: melt-timing index by snow year -------------------------------------
p_melt <- ggplot(melt, aes(x = snow_year, y = melt_doy)) +
  geom_line(colour = "steelblue", lwd = 0.75) +
  geom_point(colour = "steelblue", size = 1.5) +
  geom_line(data = melt_line, aes(x = snow_year, y = fit),
            colour = "grey20", linetype = "dashed", lwd = 0.75) +
  scale_y_continuous(
    breaks = yday(make_date(2001, 1:6, 1)),
    labels = month.abb[1:6]
  ) +
  labs(x = NULL,
       y = "Melt timing\n(FSC < 50% of peak)",
       title = paste0(massif_name, " massif, melt-timing index"),
       subtitle = paste0("Dashed: ", trend_label(tr_melt, "days")),
       caption = "Derived from monthly snowMapper FSC; precision ~weeks") +
  theme_nate

ggsave(here("output", "snow_melt_timing_tzoumerka.png"), p_melt,
       width = 8, height = 4, dpi = 300)

# Figure 3: context map of massifs and Pertouli --------------------------------
near <- massifs %>%
  filter(MapName %in% c(massif_name, "N. Pindus"))

p_map <- ggplot() +
  geom_sf(data = near, aes(fill = MapName), colour = "grey30", alpha = 0.5) +
  geom_sf(data = pertouli, fill = NA, colour = "black", lwd = 0.75) +
  scale_fill_manual(values = setNames(c("steelblue", "grey70"),
                                      c(massif_name, "N. Pindus")),
                    name = "GMBA massif") +
  coord_sf(datum = 2100) +
  labs(title = "Pertouli forest (black) within snowMapper massifs") +
  theme_nate +
  theme(axis.text = element_blank(), axis.ticks = element_blank())

ggsave(here("output", "snow_massif_map.png"), p_map,
       width = 6, height = 6, dpi = 300)

# Save derived table -----------------------------------------------------------
write_csv(melt, here("output", "snow_melt_timing_tzoumerka.csv"))
