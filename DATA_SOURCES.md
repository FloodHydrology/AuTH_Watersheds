# Data sources

The `data/` folder is not tracked in git. This file records where each dataset came from, so the project can be rebuilt.

| Dataset | Local path | Source | License / terms | Used in |
|---|---|---|---|---|
| 5 m DEM tiles, Pertouli and Taxiarchis | `data/DEM/<site>_DEM/*.img.tif` (+ `.tfw`) | Provided by Aris Kastridis (AUTh), Dec 2026. The provider has not confirmed the origin (possibly the Hellenic Cadastre 5 m DEM). The tiles carry no CRS; EGSA87 / Greek Grid (EPSG:2100) is assigned on read, as Aris confirmed. Taxiarchis has about 151 zero-fill cells, which are set to NA. | Ask Aris | `R/01_plot_dems.R` |
| University forest boundaries | `data/DEM/<site>_DEM/<site>.shp` | Provided by Aris Kastridis (AUTh), Dec 2026. EPSG:2100. | Ask Aris | `R/01_plot_dems.R`, `R/02_snow_cover_pertouli.R` |
| Sentinel-2 L2A surface reflectance, Pertouli box (forest + 1 km), Jul 15 – Nov 15 of 2022 and 2023 | `data/sentinel2/S2_<date>_<id>.tif` (+ `scene_catalog.csv`, `composites/`) | Copernicus Sentinel-2 (ESA), MGRS tile 34SEJ. Cloud-optimized GeoTIFFs from the Earth Search STAC catalog (Element 84, AWS Open Data), https://earth-search.aws.element84.com/v1, collection `sentinel-2-l2a`. Downloaded 2026-12-17. Only scenes at least 80% clear inside the forest are kept (53 scenes). Reflectance = DN × 1e-4; the −0.1 offset in the catalog metadata is **not** applied, because these files already have it removed (see the script header). Bands are reprojected to EPSG:2100 at 10 m. | Copernicus open data license; credit "Contains modified Copernicus Sentinel data 2022–2023" | `R/03_sentinel2_download.R`, `R/05_landslide_candidates.R`, verification app |
| Terrain derivatives (breached DEM, D8/D-inf flow accumulation, 10 ha streams, HAND, slope, plan curvature, TWI) | `data/terrain/*.tif` | Derived from the Pertouli 5 m DEM with WhiteboxTools v2.4 (Lindsay 2016, *Computers & Geosciences* 95:75–84) via the `whitebox` R package. | (derived) | `R/04_terrain_whitebox.R` |
| snowMapper monthly fractional snow cover, 10 Greek massifs, Nov–May 1984–2025 | `data/snowmapper/monthly_aggregates_snow_cover_greece_gmba_1984_2025.csv` | Alexopoulos, K., Willis, I., Pritchard, H., Kyros, G., Kotroni, V., & Lagouvardos, K. (2026). *Monthly Fractional Snow Cover aggregates over the Greek mountains reconstructed with snowMapper* (v1). Zenodo. https://doi.org/10.5281/zenodo.19335252. MD5 `b52945c4fbd25aa6124c7f943a90999d`, downloaded 2026-12-15. The script downloads it automatically if it is missing. | CC BY 4.0 | `R/02_snow_cover_pertouli.R` |

## Related references
- Alexopoulos, K., et al. (2026). Greek mountain snow cover halved in past four decades due to regional warming. *The Cryosphere*, 20, 2209–2236. https://doi.org/10.5194/tc-20-2209-2026
- snowMapper code: https://github.com/snowMapper/snowMapper (MIT); v1.0.0 at https://doi.org/10.5281/zenodo.17663731
- Massif polygons in the snowMapper file: GMBA Mountain Inventory v2, https://doi.org/10.48601/earthenv-t9k2-1407

- Newcomb, S. K., Van Kirk, R. W., Godsey, S. E., & Kraft, M. (2024). Alignment between water inputs and vegetation green-up reduces next year's runoff efficiency. *Hydrological Processes*, 38(6), e15211. https://doi.org/10.1002/hyp.15211
- Newcomb et al. data and code (HydroShare): http://www.hydroshare.org/resource/ff0280d1fe87494ca2f08e1f7c25ca41. The three analysis scripts (`1_TimeTrendAnalysis.Rmd`, `2_VegetationWaterAlignment.Rmd`, `3_ModelSelectionValidation.Rmd`) were downloaded 2026-12-15 to `papers/newcomb2024_hydroshare/` (not tracked); their checksums match HydroShare's. They are a reference for our VWA calculation.
- Valkaniotis, S., Taftsoglou, M., Papathanassiou, G., Samara, D., Zei, C., & Chatzitheodosiou, T. (2024). Development of a medicane-induced landslide inventory; case study of 2023 Cyclone Daniel, central Greece. *EUROENGEO 2024*. https://doi.org/10.5592/CO/EUROENGEO.2024.163 (method reference; their inventory is not public)

## Known limitations
- The public snowMapper release is monthly, averaged over each massif. The daily 100 m maps described in the paper are not published.
- Pertouli falls in the "Mt. Tzoumerka" massif (1,648 km²); about 2,250 of the forest's 3,289 ha overlap it. Treat the snow series as regional context for Pertouli, not as catchment-scale data.
- The verification app (`app/verify_landslides`) streams basemap tiles from Esri World Imagery and OpenTopoMap and links to Google Earth Web. These are viewed in the browser only; nothing is downloaded or redistributed.
