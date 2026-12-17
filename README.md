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

**First-pass landslide candidates.** We compared before (Aug 1 – Sept 3) and after (Sept 8 – Oct 15) composites, flagging pixels that lost vegetation (NDVI change) and brightened in the red band, on slopes of at least 15°. Each scar's initiation point is its highest point on the DEM. Script: [`R/04_landslide_candidates.R`](R/04_landslide_candidates.R).

![Before and after true colour](output/landslide_rgb_pre_post.png)

![Candidate landslides](output/landslide_candidates_map.png)

This produced 487 candidates, 129 of them inside the forest. Most are **not yet credible**:
- The strongest signal is flood scour along stream channels: real Daniel effects, but not hillslope landslides.
- Many small hillslope flags are probably lighting artifacts, because the post-storm images have a lower sun and deeper shadows on steep slopes.

#### Parking downhill
- **Control year:** repeat the comparison for 2022, which had no storm, to measure normal seasonal and lighting change and set the thresholds from it.
- **Channel vs. hillslope:** use flow accumulation (WhiteboxTools) to tag candidates as channel scour or hillslope failure. Only hillslope initiation points go into the road regression.
- **Minimum scar size:** raise it from 2 to about 3–4 pixels.
- **Checking tool:** build a web app for checking each candidate by eye.
- **Ask Aris:** the road layer; the DEM's acquisition year; any post-Daniel drone or aerial imagery or field notes.
- **Consider contacting Valkaniotis** about the Daniel inventory for Pertouli.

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
