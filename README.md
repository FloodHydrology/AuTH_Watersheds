# AuTH Watersheds

A collaboration between **Aris Kastridis** (Assistant Professor, Aristotle University of Thessaloniki) and **Nate Jones** (Associate Professor, University of Alabama). We study hydrologic and hydronomic processes in the AuTH experimental forests: Pertouli University Forest (Pindus Mountains) and Taxiarchis University Forest (Chalkidiki).

- Analysis scripts: [`R/`](R/)
- Figures and derived tables: [`output/`](output/)
- Data provenance: [`DATA_SOURCES.md`](DATA_SOURCES.md). Raw data are not tracked in git.

---

## Progress log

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
