#-------------------------------------------------------------------------------
# Title:   Landslide candidate verification app (Storm Daniel, Pertouli)
# Purpose: Step through the Sentinel-2 landslide candidates from
#          R/05_landslide_candidates.R and record a verdict for each by eye.
#
# Run from the project root (RStudio console):
#     shiny::runApp("app/verify_landslides")
#
# What you see for each candidate:
#   - Before / after Sentinel-2 2023 composites, in true colour or false colour
#     (SWIR1-NIR-red: fresh bare soil/rock = pink-brown, forest = green), plus
#     excess dNDVI, with the scar outline (yellow) and initiation point (red).
#     Contrast is stretched per chip (shared by before and after so they stay
#     comparable); a brightness slider adjusts it.
#   - A zoomable high-resolution basemap (Esri World Imagery; image date varies,
#     usually more recent than Sentinel-2 and much sharper)
#   - A link that opens the spot in Google Earth Web (use its historical imagery
#     slider to compare pre- and post-September 2023)
#
# What you record (saved immediately to output/landslides/verification.csv):
#   verdict: landslide | channel / debris flow | not a landslide | unsure
#   road visibly involved (yes/no), notes, reviewer
#   corrected initiation point: press "Move initiation point", then click the map
#   missed landslides: press "Add missed landslide", then click the map
#
# Navigation: Prev / Next (or left / right arrow keys) step through every
#   candidate, reviewed or not; "Next unreviewed" (key u) jumps ahead to the
#   next one without a verdict. Revisiting a candidate loads its saved verdict;
#   saving again overwrites it.
# Keyboard: 1-4 = verdict, Enter = save & next, left/right (or p/n) =
#           previous/next, u = next unreviewed
#           (shortcuts are off while typing in a text box)
#
# Records are keyed by cand_id (initiation point on a 10 m grid), so they
# survive re-running R/05 as long as that scar's initiation pixel is unchanged.
#-------------------------------------------------------------------------------

library(shiny)
library(bslib)
library(leaflet)
library(terra)
library(sf)
library(tidyverse)
library(here)

# Data -------------------------------------------------------------------------
ls_dir   <- here("output", "landslides")
comp_dir <- here("data", "sentinel2", "composites")
ver_file <- Sys.getenv("VERIFY_FILE", file.path(ls_dir, "verification.csv"))  # env var used only by tests

scars <- st_read(file.path(ls_dir, "landslide_candidates.gpkg"), "scars", quiet = TRUE)
scars_ll <- st_transform(scars, 4326)

pre_all  <- rast(file.path(comp_dir, "pre_bands.tif"))
post_all <- rast(file.path(comp_dir, "post_bands.tif"))
display_bands <- list(tc = c("red", "green", "blue"),
                      fc = c("swir16", "nir", "red"))
excess   <- rast(file.path(comp_dir, "excess_change.tif"))[["excess_dNDVI"]]

pertouli <- st_read(here("data", "DEM", "pertouli_DEM", "pertouli.shp"), quiet = TRUE) %>%
  st_set_crs(2100)


verdicts <- c("Landslide (1)"              = "landslide",
              "Channel / debris flow (2)"  = "channel_debris_flow",
              "Not a landslide (3)"        = "not_landslide",
              "Unsure (4)"                 = "unsure")

ver_cols <- cols(cand_id = "c", verdict = "c", road_involved = "l",
                 init_x = "d", init_y = "d", notes = "c", reviewer = "c",
                 timestamp = "c")

read_ver <- function() {
  if (file.exists(ver_file)) read_csv(ver_file, col_types = ver_cols)
  else tibble(cand_id = character(), verdict = character(), road_involved = logical(),
              init_x = double(), init_y = double(), notes = character(),
              reviewer = character(), timestamp = character())
}

# Chip plotting ----------------------------------------------------------------
# Window scales with the scar: half-width = 1.5 x the scar's longest side
# + 30 m (minimum 80 m, i.e. a 160 m / 16-pixel chip), times the zoom-out
# factor from the slider. Small slides fill the chip; large ones keep context.
scar_half <- function(scar, zoom_out = 1, min_half = 80) {
  bb   <- st_bbox(scar)
  span <- max(bb["xmax"] - bb["xmin"], bb["ymax"] - bb["ymin"])
  unname(max(min_half, 1.5 * span + 30) * zoom_out)
}

chip_window <- function(scar, zoom_out = 1) {
  bb <- st_bbox(scar)
  cx <- mean(bb[c("xmin", "xmax")]); cy <- mean(bb[c("ymin", "ymax")])
  half <- scar_half(scar, zoom_out)
  ext(cx - half, cx + half, cy - half, cy + half)
}

# Per-chip stretch: 2-98% of each band over BOTH dates in the window, so the
# before and after chips share one stretch and stay comparable
chip_stretch <- function(win, bands) {
  both <- c(crop(pre_all[[bands]], win), crop(post_all[[bands]], win))
  map(bands, function(b) {
    v <- values(both[[names(both) == b]])
    quantile(v, c(0.02, 0.98), na.rm = TRUE)
  }) %>% set_names(bands)
}

plot_rgb_chip <- function(r, win, bands, lims, bright, scar, pt, title) {
  chip <- crop(r[[bands]], win)
  for (i in seq_along(bands)) {
    l <- lims[[bands[i]]]
    chip[[i]] <- clamp(bright * (chip[[i]] - l[1]) / diff(l), 0, 1) * 255
  }
  par(mar = c(0.5, 0.5, 2, 0.5))
  plotRGB(chip, r = 1, g = 2, b = 3, axes = FALSE, mar = c(0.5, 0.5, 2, 0.5))
  title(title, cex.main = 1.2)
  plot(st_geometry(scar), border = "yellow", lwd = 2, add = TRUE)
  points(pt[1], pt[2], pch = 21, bg = "red", col = "white", cex = 1.6)
}

plot_change_chip <- function(win, scar, pt) {
  chip <- crop(excess, win)
  par(mar = c(0.5, 0.5, 2, 0.5))
  plot(chip, col = colorRampPalette(c("firebrick", "grey95", "darkgreen"))(101),
       range = c(-0.4, 0.4), axes = FALSE, legend = TRUE, mar = c(0.5, 0.5, 2, 3),
       main = "Excess dNDVI (2023 - 2022)")
  plot(st_geometry(scar), border = "black", lwd = 2, add = TRUE)
  points(pt[1], pt[2], pch = 21, bg = "red", col = "white", cex = 1.6)
}

# UI ---------------------------------------------------------------------------
keys_js <- "
$(document).on('keydown', function(e) {
  var tag = (e.target.tagName || '').toLowerCase();
  if (tag === 'input' || tag === 'textarea') return;
  var map = {'1':'landslide','2':'channel_debris_flow','3':'not_landslide','4':'unsure'};
  if (map[e.key]) {
    $('input[name=verdict][value=' + map[e.key] + ']').prop('checked', true).trigger('change');
  } else if (e.key === 'Enter') { $('#save').click(); }
  else if (e.key === 'n' || e.key === 'ArrowRight') { $('#next').click(); }
  else if (e.key === 'p' || e.key === 'ArrowLeft')  { $('#prev').click(); }
  else if (e.key === 'u') { $('#next_unrev').click(); }
});
"

ui <- page_sidebar(
  title = "Storm Daniel landslide candidates, Pertouli: verification",
  theme = bs_theme(version = 5, bootswatch = "flatly"),
  tags$head(tags$script(HTML(keys_js))),
  sidebar = sidebar(
    width = 340,
    textInput("reviewer", "Reviewer", value = ""),
    checkboxInput("forest_only", "Only candidates inside the forest", TRUE),
    selectInput("cand", "Candidate", choices = NULL),
    layout_columns(actionButton("prev", "← Prev", class = "btn-outline-primary"),
                   actionButton("next", "Next →", class = "btn-outline-primary")),
    actionButton("next_unrev", "Next unreviewed (u)", class = "btn-outline-secondary"),
    strong(textOutput("position")),
    textOutput("progress"),
    radioButtons("display", "Image",
                 c("False colour (SWIR-NIR-red)" = "fc", "True colour" = "tc"),
                 inline = FALSE),
    sliderInput("bright", "Brightness", min = 0.5, max = 2.5, value = 1.2, step = 0.1),
    sliderInput("zoom_out", "Zoom out (x; 1 = fit to scar)", min = 0.5, max = 5, value = 1, step = 0.25),
    hr(),
    radioButtons("verdict", "Verdict", choices = verdicts, selected = character(0)),
    checkboxInput("road", "Road visibly involved", FALSE),
    textAreaInput("notes", "Notes", rows = 3),
    layout_columns(actionButton("arm_move", "Move initiation point", class = "btn-warning"),
                   actionButton("reset_pt", "Reset point")),
    actionButton("arm_add", "Add missed landslide", class = "btn-info"),
    actionButton("save", "Save & next (Enter)", class = "btn-primary"),
    textOutput("status")
  ),
  layout_columns(
    col_widths = c(4, 4, 4),
    card(card_header("Before"), plotOutput("pre", height = "300px")),
    card(card_header("After"),  plotOutput("post", height = "300px")),
    card(card_header("Change"), plotOutput("chg", height = "300px"))
  ),
  layout_columns(
    col_widths = c(8, 4),
    card(card_header("High-resolution basemap (click to correct the initiation point)"),
         leafletOutput("map", height = "420px")),
    card(card_header("Candidate"), tableOutput("info"), uiOutput("gearth"))
  )
)

# Server -----------------------------------------------------------------------
server <- function(input, output, session) {

  ver     <- reactiveVal(read_ver())
  clicked <- reactiveVal(NULL)   # corrected initiation point (EPSG:2100)
  mode    <- reactiveVal("none") # what the next map click does: none / move / add

  observeEvent(input$arm_move, {
    mode("move")
    output$status <- renderText("Click the map at the initiation point.")
  })
  observeEvent(input$arm_add, {
    mode("add")
    output$status <- renderText("Click the map at the missed landslide's initiation point.")
  })
  observeEvent(input$reset_pt, {
    clicked(NULL); mode("none")
    output$status <- renderText("Initiation point reset to the detected one (not saved yet).")
  })

  # Candidate list respecting filters
  cand_list <- reactive({
    s <- scars
    if (isTRUE(input$forest_only)) s <- filter(s, in_forest)
    arrange(s, desc(area_m2))$cand_id
  })

  observe({
    ids <- cand_list()
    sel <- isolate(input$cand)
    updateSelectInput(session, "cand", choices = ids,
                      selected = if (!is.null(sel) && sel %in% ids) sel else ids[1])
  })

  step <- function(by) {
    ids <- cand_list(); i <- match(input$cand, ids)
    if (length(ids) == 0) return()
    i <- if (is.na(i)) 1 else min(max(i + by, 1), length(ids))
    updateSelectInput(session, "cand", selected = ids[i])
  }
  observeEvent(input[["next"]], step(1))
  observeEvent(input$prev, step(-1))
  observeEvent(input$next_unrev, {
    ids <- cand_list(); i <- match(input$cand, ids); if (is.na(i)) i <- 0
    todo <- which(!ids %in% ver()$cand_id)
    nxt  <- c(todo[todo > i], todo)[1]          # wrap around to the start
    if (is.na(nxt)) output$status <- renderText("All candidates in this list are reviewed.")
    else updateSelectInput(session, "cand", selected = ids[nxt])
  })

  output$position <- renderText({
    ids <- cand_list(); i <- match(input$cand, ids)
    rec <- filter(ver(), cand_id == input$cand)
    sprintf("Candidate %d of %d · %s", i, length(ids),
            if (nrow(rec) == 1) paste("saved verdict:", rec$verdict) else "not reviewed")
  })

  cur <- reactive({
    req(input$cand)
    filter(scars, cand_id == input$cand)
  })

  # Load any saved record into the form when the candidate changes
  observeEvent(input$cand, {
    rec <- filter(ver(), cand_id == input$cand)
    clicked(NULL); mode("none")
    if (nrow(rec) == 1) {
      updateRadioButtons(session, "verdict", selected = rec$verdict)
      updateCheckboxInput(session, "road", value = isTRUE(rec$road_involved))
      updateTextAreaInput(session, "notes", value = coalesce(rec$notes, ""))
      if (!is.na(rec$init_x)) clicked(c(rec$init_x, rec$init_y))
    } else {
      updateRadioButtons(session, "verdict", selected = character(0))
      updateCheckboxInput(session, "road", value = FALSE)
      updateTextAreaInput(session, "notes", value = "")
    }
  })

  init_pt <- reactive({
    s <- cur()
    if (!is.null(clicked())) clicked() else c(s$init_x, s$init_y)
  })

  output$progress <- renderText({
    ids <- if (isTRUE(input$forest_only)) filter(scars, in_forest)$cand_id else scars$cand_id
    sprintf("Reviewed %d of %d candidates", sum(ids %in% ver()$cand_id), length(ids))
  })

  chip <- reactive({
    s <- cur(); win <- chip_window(s, input$zoom_out); bands <- display_bands[[input$display]]
    list(s = s, win = win, bands = bands, lims = chip_stretch(win, bands))
  })
  output$pre  <- renderPlot({ k <- chip(); plot_rgb_chip(pre_all,  k$win, k$bands, k$lims, input$bright, k$s, init_pt(), "Aug 1 - Sep 3, 2023") })
  output$post <- renderPlot({ k <- chip(); plot_rgb_chip(post_all, k$win, k$bands, k$lims, input$bright, k$s, init_pt(), "Sep 8 - Oct 15, 2023") })
  output$chg  <- renderPlot({ k <- chip(); plot_change_chip(k$win, k$s, init_pt()) })

  output$info <- renderTable({
    s <- st_drop_geometry(cur())
    tibble(
      Field = c("ID", "Area (m2)", "Mean slope (deg)", "Initiation elev (m)",
                "Catchment area at initiation (m2)", "Excess dNDVI", "Inside forest"),
      Value = c(s$cand_id, round(s$area_m2), round(s$mean_slope, 1), round(s$init_elev),
                format(round(s$init_area_m2), big.mark = ","),
                round(s$mean_excess_dndvi, 2), s$in_forest)
    )
  })

  output$gearth <- renderUI({
    p <- st_transform(st_sfc(st_point(init_pt()), crs = 2100), 4326) %>% st_coordinates()
    url <- sprintf("https://earth.google.com/web/@%.6f,%.6f,1200a,700d,35y,0h,45t,0r",
                   p[2], p[1])
    tags$a(href = url, target = "_blank", "Open in Google Earth (use historical imagery)")
  })

  # Map --------------------------------------------------------------------------
  output$map <- renderLeaflet({
    leaflet() %>%
      addProviderTiles(providers$Esri.WorldImagery, group = "Esri imagery") %>%
      addProviderTiles(providers$OpenTopoMap, group = "Topo") %>%
      addPolylines(data = st_transform(st_cast(pertouli, "MULTILINESTRING"), 4326),
                   color = "white", weight = 2) %>%
      addLayersControl(baseGroups = c("Esri imagery", "Topo"),
                       options = layersControlOptions(collapsed = TRUE))
  })

  observe({
    s  <- st_transform(cur(), 4326)
    p  <- st_transform(st_sfc(st_point(init_pt()), crs = 2100), 4326) %>% st_coordinates()
    # Basemap framed to the same window as the chips
    e  <- as.vector(chip_window(cur(), input$zoom_out))   # xmin, xmax, ymin, ymax
    bb <- st_bbox(c(xmin = e[[1]], ymin = e[[3]], xmax = e[[2]], ymax = e[[4]]), crs = st_crs(2100)) %>%
      st_as_sfc() %>% st_transform(4326) %>% st_bbox()
    others <- filter(scars_ll, cand_id != input$cand)
    leafletProxy("map") %>%
      clearGroup("cand") %>%
      addPolygons(data = others, group = "cand", color = "orange", weight = 1,
                  fill = FALSE, opacity = 0.7) %>%
      addPolygons(data = s, group = "cand", color = "yellow", weight = 3, fill = FALSE) %>%
      addCircleMarkers(lng = p[1], lat = p[2], group = "cand", radius = 6,
                       color = "white", fillColor = "red", fillOpacity = 1, weight = 2) %>%
      fitBounds(bb[["xmin"]], bb[["ymin"]], bb[["xmax"]], bb[["ymax"]])
  })

  # Map clicks: move initiation point, or add a missed landslide
  observeEvent(input$map_click, {
    xy <- st_transform(st_sfc(st_point(c(input$map_click$lng, input$map_click$lat)),
                              crs = 4326), 2100) %>% st_coordinates()
    if (mode() == "none") {
      output$status <- renderText("Press 'Move initiation point' or 'Add missed landslide' first.")
    } else if (mode() == "move") {
      clicked(c(xy[1], xy[2])); mode("none")
      output$status <- renderText("Initiation point moved (press Save to keep it).")
    } else {
      mode("none")
      id  <- sprintf("MISSED_E%d_N%d", round(xy[1] / 10) * 10, round(xy[2] / 10) * 10)
      rec <- tibble(cand_id = id, verdict = "landslide", road_involved = input$road,
                    init_x = xy[1], init_y = xy[2],
                    notes = paste("Missed by detection.", input$notes),
                    reviewer = input$reviewer, timestamp = format(Sys.time()))
      v <- bind_rows(filter(ver(), cand_id != id), rec)
      write_csv(v, ver_file); ver(v)
      leafletProxy("map") %>%
        addCircleMarkers(lng = input$map_click$lng, lat = input$map_click$lat,
                         radius = 6, color = "white", fillColor = "deepskyblue",
                         fillOpacity = 1, weight = 2)
      output$status <- renderText(sprintf("Added missed landslide %s.", id))
    }
  })

  # Save -------------------------------------------------------------------------
  observeEvent(input$save, {
    if (is.null(input$verdict) || length(input$verdict) == 0) {
      output$status <- renderText("Pick a verdict first.")
      return()
    }
    corrected <- clicked()
    rec <- tibble(cand_id = input$cand, verdict = input$verdict,
                  road_involved = input$road,
                  init_x = if (is.null(corrected)) NA_real_ else corrected[1],
                  init_y = if (is.null(corrected)) NA_real_ else corrected[2],
                  notes = input$notes, reviewer = input$reviewer,
                  timestamp = format(Sys.time()))
    old <- filter(ver(), cand_id == input$cand)
    v <- bind_rows(filter(ver(), cand_id != input$cand), rec)
    write_csv(v, ver_file); ver(v)
    output$status <- renderText(
      if (nrow(old) == 1 && old$verdict != input$verdict)
        sprintf("Saved %s as '%s' (overwrote '%s').", input$cand, input$verdict, old$verdict)
      else sprintf("Saved %s as '%s'.", input$cand, input$verdict))
    step(1)
  })
}

shinyApp(ui, server)
