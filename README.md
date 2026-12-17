# AuTH Watersheds

A collaboration between **Aris Kastridis** (Assistant Professor, Aristotle University of Thessaloniki) and **Nate Jones** (Associate Professor, University of Alabama). We study hydrologic and hydronomic processes in the AuTH experimental forests: Pertouli University Forest (Pindus Mountains) and Taxiarchis University Forest (Chalkidiki).

- Analysis scripts: [`R/`](R/)
- Figures and derived tables: [`output/`](output/)
- Data provenance: [`DATA_SOURCES.md`](DATA_SOURCES.md). Raw data are not tracked in git.

---

## Progress log

### 2026-12-17

**New question: do unpaved roads drive landslides?** Storm Daniel (Sept 4–7, 2023) triggered thousands of landslides along the Pindus. We will map where landslides started at Pertouli and test, with logistic regression, whether distance to roads explains initiation after accounting for topography (slope, plan curvature, TWI). Aris will supply the road layer, and the DEM predates Daniel.

**Literature.** [Valkaniotis et al. (2024)](https://doi.org/10.5592/CO/EUROENGEO.2024.163) mapped more than 3,000 Daniel landslides in western Thessaly from Sentinel-2, Planet and field surveys, and Pertouli lies inside their inventory. Their data aren't public. Two coauthors, Papathanassiou and Samara, are at AUTh Geology. Storm Ianos (2020) caused only a few landslides near Pertouli.

**Sentinel-2 download.** Nate downloaded every clear Sentinel-2 scene over Pertouli from July to November 2023: 29 scenes that are at least 80% cloud-free inside the forest. Clear scenes exist on Sept 10 and 13, within a week of the storm. Script: [`R/03_sentinel2_download.R`](R/03_sentinel2_download.R).

**First-pass landslide candidates (morning).** We compared before (Aug 1 – Sept 3) and after (Sept 8 – Oct 15) composites, flagging pixels that lost vegetation (NDVI change) and brightened in the red band, on slopes of at least 15°. This produced 487 candidates, but most weren't credible:
- **Flood scour:** the strongest signal ran along stream channels. These are real Daniel effects, but not hillslope landslides.
- **Lighting artifacts:** many small hillslope flags came from the lower sun and deeper shadows in the post-storm images.

![Before and after true colour](output/landslide_rgb_pre_post.png)

**Refined candidates (afternoon).** Four changes:
1. **Terrain layers from WhiteboxTools:** breached DEM, D8 and D-infinity flow accumulation, slope, plan curvature, TWI and HAND. Script: [`R/04_terrain_whitebox.R`](R/04_terrain_whitebox.R).
2. **Valley-floor mask:** channels are cells with D8 catchment area of at least 10 ha. Pixels at or below 2 m height above the nearest channel (HAND) are removed.
3. **Control year:** we downloaded 24 clear scenes from 2022, a storm-free year, for the same calendar windows. A candidate must show change in 2023 **and** change beyond the normal 2022 change. Requiring both removes the seasonal and lighting effects, and also stops artifacts in the 2022 images from creating false 2023 losses.
4. **Minimum scar size:** raised from 2 to 3 pixels (300 m²).

Script: [`R/05_landslide_candidates.R`](R/05_landslide_candidates.R).

![Seasonal correction](output/landslide_seasonal_correction.png)

![Candidate landslides](output/landslide_candidates_map.png)

This left **91 candidates, 25 of them inside the forest.** They are still unverified.

**Verification app.** A Shiny app for checking each candidate by eye. For each one it shows:
- before and after Sentinel-2 images;
- excess NDVI change;
- a zoomable high-resolution basemap;
- a Google Earth link for historical imagery.

You record a verdict (landslide / channel or debris flow / not a landslide / unsure), whether a road is visibly involved, and notes. You can click the map to correct an initiation point or to add a landslide the detection missed. Verdicts save to `output/landslides/verification.csv`.

![Verification app](output/verification_app_screenshot.png)

**To open the app:**
1. Open `AuTH_Watersheds.Rproj` in RStudio.
2. Run `shiny::runApp("app/verify_landslides")` in the console, or open `app/verify_landslides/app.R` and click **Run App**.

It needs the local `data/` folder, which isn't on GitHub, so it runs only on a machine that has the downloaded data.

#### Parking downhill
**Roadmap:** (1) improve the app → (2) verify landslide points → (3) compute terrain metrics at points → (4) fit the logistic regression.

1. **App improvements:**
   - **Done:**
     - per-chip contrast;
     - a false-colour view (SWIR–NIR–red), where fresh scars show bright magenta;
     - a brightness slider;
     - buttons to move or reset the initiation point and to add a missed landslide;
     - Prev/Next with the arrow keys, plus "Next unreviewed" (key u);
     - re-saving overwrites an earlier verdict;
     - chips and basemap zoom to each scar's size, with a zoom-out slider.
   - **Status at end of day:** 28 candidates checked: 6 landslides, 13 not landslides, 9 unsure. Revisit the unsure ones with the new zoom.
   - **Nate's observation: scar areas are biased.** Large slides are undermapped and small slides are overmapped.
     - **Small slides:** a slide only a few metres wide lights up whole 10 m pixels, which the reprojection then smooths. The 3-pixel minimum also sets a 300 m² floor.
     - **Large slides:** patchy interiors, debris and shadow fall below the strict thresholds.
     - **Why it matters for the regression:** areas aren't used, but if a large scar's top is missed, its initiation point sits too low.
     - **Fixes:**
       - Grow scars from strict seed pixels into neighbours that pass looser thresholds (two-level thresholding).
       - Avoid bilinear smoothing, by working in the native UTM grid or using nearest-neighbour resampling.
       - Correct initiation points in the app while verifying.
   - **Still to do:** show the Esri image date. The basemap may predate Daniel; the first candidate shows no scar on it.
2. **Verification:**
   - Check the 25 candidates inside the forest, then the 66 outside it.
   - **Misses:** record missed slides as you go. The excess red-band threshold is strict (0.36). If many slides are missed, loosen it.
   - **Small channels:** debris flows in channels smaller than 10 ha aren't masked; label them "channel/debris flow." If they dominate, try 5 ha.
3. **Terrain metrics:**
   - **Presences:** verified initiation points.
   - **Absences:** random points outside scars and the valley floor.
   - **Predictors:** extract slope, plan curvature and TWI (already computed in `R/04`) plus road terms.
4. **Model:**
   - **Fit:** logistic regression of initiation on terrain + distance to road.
   - **Road terms to consider:** whether a point sits above or below a road, and the contributing area a road funnels to it.
- **Ask Aris:**
  - the road layer, and when the roads were built;
  - the DEM's acquisition year (does it predate Ianos in 2020?);
  - any post-Daniel drone, aerial or field data;
  - a geologic map.
- **Consider contacting Valkaniotis or Papathanassiou** (AUTh Geology) about their Daniel inventory for Pertouli. It would give an independent accuracy check.

### 2026-12-15

**DEMs for both forests.** Aris shared 5 m DEMs and boundary shapefiles for Pertouli and Taxiarchis. The DEM tiles had no projection, so we assigned Greek Grid (EGSA87, EPSG:2100) to them, as Aris confirmed. Script: [`R/01_plot_dems.R`](R/01_plot_dems.R).

| Pertouli | Taxiarchis |
|---|---|
| ![Pertouli DEM](output/dem_pertouli.png) | ![Taxiarchis DEM](output/dem_taxiarchis.png) |

**Snow products at Pertouli.** Nate explored snow-cover products for Pertouli. The best available record is **snowMapper** ([Alexopoulos et al. 2026](https://doi.org/10.5194/tc-20-2209-2026)): monthly fractional snow cover for 1984–2025, averaged over the Mt. Tzoumerka massif, which contains Pertouli. Peak snow cover has declined significantly (about −0.05 per decade). A melt-timing index trends slightly earlier, but that trend is not significant, and monthly data can only resolve changes of a few weeks. The daily 100 m snowMapper maps are not public. Script: [`R/02_snow_cover_pertouli.R`](R/02_snow_cover_pertouli.R).

![Monthly snow cover](output/snow_fsc_monthly_tzoumerka.png)

![Melt timing](output/snow_melt_timing_tzoumerka.png)

**Next steps identified.**
- Our goal is to adapt the Vegetation–Water Alignment approach of [Newcomb et al. (2024)](https://doi.org/10.1002/hyp.15211) to Pertouli.
- That approach needs snow water equivalent (SWE), which we lack. The plan is to model daily water inputs with [ERA5-Land](https://www.ecmwf.int/en/era5-land), checked against satellite snow cover.
- The stream gage records stage only, so we will need a rating curve to get discharge.
