# Data Inventory and Attribution

All geospatial and meteorological inputs in this folder are genuine public datasets retrieved for three Sri Lankan urban domains ($400\,\text{m} \times 400\,\text{m}$ each).

| File | Description | Source (with link) | Licence | Date accessed |
|---|---|---|---|---|
| `osm_colombo_fort.json` | 135 building polygons, $80\times80$ mask ($\lambda_p=0.360$) for Colombo Fort (`6.9338, 79.8442`) | [OpenStreetMap](https://www.openstreetmap.org/copyright) via [Overpass API](https://overpass-api.de/) | ODbL 1.0 | 2026-11-19 |
| `osm_malabe_campus.json` | 168 building polygons, $80\times80$ mask ($\lambda_p=0.187$) for Malabe Campus Corridor (`6.9147, 79.9729`) | [OpenStreetMap](https://www.openstreetmap.org/copyright) via [Overpass API](https://overpass-api.de/) | ODbL 1.0 | 2026-11-19 |
| `osm_kandy_center.json` | 196 building polygons, $80\times80$ mask ($\lambda_p=0.274$) for Kandy City Centre (`7.2931, 80.6350`) | [OpenStreetMap](https://www.openstreetmap.org/copyright) via [Overpass API](https://overpass-api.de/) | ODbL 1.0 | 2026-11-19 |
| `era5_colombo_fort_2024.csv` | Full 2024 hourly temperature, surface pressure, 10 m wind speed/direction/gusts, solar radiation (elev. 16 m) | [Open-Meteo Historical Weather API (ERA5)](https://open-meteo.com/en/docs/historical-weather-api) | CC BY 4.0 | 2026-11-19 |
| `era5_malabe_campus_2024.csv` | Full 2024 hourly ERA5 meteorology for Malabe Campus Corridor (elev. 25 m) | [Open-Meteo Historical Weather API (ERA5)](https://open-meteo.com/en/docs/historical-weather-api) | CC BY 4.0 | 2026-11-19 |
| `era5_kandy_center_2024.csv` | Full 2024 hourly ERA5 meteorology for Kandy City Centre (elev. 505 m) | [Open-Meteo Historical Weather API (ERA5)](https://open-meteo.com/en/docs/historical-weather-api) | CC BY 4.0 | 2026-11-19 |
| `presets_bundle.json` | Combined site masks, sparse potential-flow basis arrays, and 4 × 24h ERA5 presets (698 KB) | Derived from the above OSM & ERA5 files | ODbL 1.0 / CC BY 4.0 | 2026-11-19 |

**Attribution notes:** Map data copyrighted OpenStreetMap contributors and available from https://www.openstreetmap.org. Historical weather data provided by Open-Meteo (ERA5 reanalysis, Copernicus Climate Change Service / ECMWF) under CC BY 4.0.
