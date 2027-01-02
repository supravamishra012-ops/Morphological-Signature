# Data sources and licences

| Data | Used for | Source | Terms |
|---|---|---|---|
| Streets, administrative areas | `data/admin_areas.gpkg`, `data/city_areas_300.gpkg`, all street metrics, maps | © [OpenStreetMap](https://www.openstreetmap.org/copyright) contributors, through the [Overture Maps Foundation](https://overturemaps.org/), release 2026-12-16.0 | Open Database License (ODbL) 1.0 |
| GHS-POP R2023A, GHS-BUILT-S R2023A | City areas, population, built-up surface | [Global Human Settlement Layer](https://human-settlement.emergency.copernicus.eu/), European Commission, Joint Research Centre | Free reuse with credit to the source |
| Subnational HDI, version 7.0 | `hdi` | [Global Data Lab](https://globaldatalab.org/shdi/), Subnational Human Development Database (Smits and Permanyer, 2019) | [Terms of the Global Data Lab](https://globaldatalab.org/termsofuse/): non-commercial use, credit to the source. Please get the database itself from the Global Data Lab |
| District estimates of the HDI, 2019 | `hdi` | Sherman et al. (2026), <https://doi.org/10.1038/s41467-026-68805-6>, data at <https://www.mosaiks.org/hdi> | See the page of the data |
| National HDI for 2023 | HDI tier, `national_hdi`, `hdi` | United Nations Development Programme, Human Development Report 2025 | CC BY 3.0 IGO |
| Completeness of the OpenStreetMap roads by country | `osm_completeness.csv` | Barrington-Leigh and Millard-Ball (2017), <https://doi.org/10.1371/journal.pone.0180698> | CC BY 4.0 |
| Census counts 2017 and 2018 | `data/census_units.gpkg` | CAPMAS (Egypt), INSTAT (Madagascar) | Credit to the source |
| Population growth since the census | `data/census_units.gpkg` | United Nations, World Population Prospects 2024 | CC BY 3.0 IGO |
| Outlines of four districts in Madagascar | `data/census_units.gpkg` | [geoBoundaries](https://www.geoboundaries.org/) (Runfola et al., 2020) | Credit to the source |
| Land outline | `land.geojson` | [Natural Earth](https://www.naturalearthdata.com/) | Public domain |

The files in `data` and `results` that are derived from OpenStreetMap are offered under the Open Database License
(<https://opendatacommons.org/licenses/odbl/1-0/>). If you use them, credit "© OpenStreetMap contributors".
