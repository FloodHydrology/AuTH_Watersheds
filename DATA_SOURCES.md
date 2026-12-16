# Data sources

The `data/` folder is not tracked in git. This file records where each dataset came from, so the project can be rebuilt.

| Dataset | Local path | Source | License / terms | Used in |
|---|---|---|---|---|
| 5 m DEM tiles, Pertouli and Taxiarchis | `data/DEM/<site>_DEM/*.img.tif` (+ `.tfw`) | Provided by Aris Kastridis (AUTh), Dec 2026. The provider has not confirmed the origin (possibly the Hellenic Cadastre 5 m DEM). The tiles carry no CRS; EGSA87 / Greek Grid (EPSG:2100) is assigned on read, as Aris confirmed. Taxiarchis has about 151 zero-fill cells, which are set to NA. | Ask Aris | `R/01_plot_dems.R` |
| University forest boundaries | `data/DEM/<site>_DEM/<site>.shp` | Provided by Aris Kastridis (AUTh), Dec 2026. EPSG:2100. | Ask Aris | `R/01_plot_dems.R`, `R/02_snow_cover_pertouli.R` |
| snowMapper monthly fractional snow cover, 10 Greek massifs, Nov–May 1984–2025 | `data/snowmapper/monthly_aggregates_snow_cover_greece_gmba_1984_2025.csv` | Alexopoulos, K., Willis, I., Pritchard, H., Kyros, G., Kotroni, V., & Lagouvardos, K. (2026). *Monthly Fractional Snow Cover aggregates over the Greek mountains reconstructed with snowMapper* (v1). Zenodo. https://doi.org/10.5281/zenodo.19335252. MD5 `b52945c4fbd25aa6124c7f943a90999d`, downloaded 2026-12-15. The script downloads it automatically if it is missing. | CC BY 4.0 | `R/02_snow_cover_pertouli.R` |

## Related references
- Alexopoulos, K., et al. (2026). Greek mountain snow cover halved in past four decades due to regional warming. *The Cryosphere*, 20, 2209–2236. https://doi.org/10.5194/tc-20-2209-2026
- snowMapper code: https://github.com/snowMapper/snowMapper (MIT); v1.0.0 at https://doi.org/10.5281/zenodo.17663731
- Massif polygons in the snowMapper file: GMBA Mountain Inventory v2, https://doi.org/10.48601/earthenv-t9k2-1407

- Newcomb, S. K., Van Kirk, R. W., Godsey, S. E., & Kraft, M. (2024). Alignment between water inputs and vegetation green-up reduces next year's runoff efficiency. *Hydrological Processes*, 38(6), e15211. https://doi.org/10.1002/hyp.15211
- Newcomb et al. data and code (HydroShare): http://www.hydroshare.org/resource/ff0280d1fe87494ca2f08e1f7c25ca41. The three analysis scripts (`1_TimeTrendAnalysis.Rmd`, `2_VegetationWaterAlignment.Rmd`, `3_ModelSelectionValidation.Rmd`) were downloaded 2026-12-15 to `papers/newcomb2024_hydroshare/` (not tracked); their checksums match HydroShare's. They are a reference for our VWA calculation.

## Known limitations
- The public snowMapper release is monthly, averaged over each massif. The daily 100 m maps described in the paper are not published.
- Pertouli falls in the "Mt. Tzoumerka" massif (1,648 km²); about 2,250 of the forest's 3,289 ha overlap it. Treat the snow series as regional context for Pertouli, not as catchment-scale data.
