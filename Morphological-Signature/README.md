# Street-network form of 300 cities in 30 countries

Code and data of a study that asks how far the form of a city's street network follows human development, population
density or the country. The networks are built with [OSMnx](https://github.com/gboeing/osmnx) and structured as graphs of
nodes and edges with [City2Graph](https://github.com/c2g-dev/city2graph).

- 300 cities, ten in each of 30 countries (100 cities in each HDI tier)
- Study area: the city itself, found with one rule for all cities (see `step1_city_areas.py`)
- Four metrics: intersection density, average edge length, network redundancy (streets per node), dead-end ratio

## Source of the streets

The streets behind the values in `results` are those of OpenStreetMap, taken from the
[Overture Maps](https://docs.overturemaps.org/guides/transportation/) release 2026-12-16.0, a public copy of the
OpenStreetMap roads. Roads from other sources were left out. The road classes are those of the OSMnx network type `drive`,
and the graph was built and simplified with OSMnx and City2Graph.

`step2_streets.py` downloads the same streets directly from OpenStreetMap with OSMnx. Its values therefore differ slightly
from those in `results`.

## HDI values are not included

The HDI values come from three sources: district estimates (Sherman et al., 2026), regional values of the Global Data Lab
(Subnational HDI Database 7.0) and national values for 2023 (United Nations Development Programme, Human Development Report
2025). The Global Data Lab does not allow its data to be passed on, so the HDI value of each city is left out of all files,
and so are the 18 maps of Appendix A, whose titles give it (they are in the paper). Everything else is complete, also the
source of the value of every city. The tables in `results/analysis_results.xlsx` give HDI only as means of groups.

| Step | Needs the HDI values? |
|---|---|
| 1, city areas | No |
| 2, streets and metrics | No |
| 3, tables | Yes, add the columns `hdi` and `national_hdi` to `cities_300.csv` first |
| 4, figures | Yes, run step 3 first |

Add two columns to `cities_300.csv`. Values are between 0 and 1, with a point as decimal sign.

`national_hdi` is the national value for 2023 of the Human Development Report 2025, from
<https://hdr.undp.org/data-center/documentation-and-downloads>. `hdi` depends on the column `hdi_source`:

- `district`: the ADM2 estimate of the unit in `hdi_unit` and `hdi_unit_code` from <https://www.mosaiks.org/hdi>
- `region`: the value of the region in `hdi_unit_code` from <https://globaldatalab.org/shdi/>. For the Czech Republic,
  Morocco, the Philippines and South Korea, add the difference between `national_hdi` and the national value of the
  Global Data Lab
- `national`: the value in `national_hdi`

District and national values were used with two decimals, so small differences from the tables are possible.

## Contents

| File | Content |
|---|---|
| `cities_300.csv` | The cities: centre point, OpenStreetMap area, HDI tier, and source of the HDI value (district, region or national) with the name and code of the unit |
| `data/city_areas_300.gpkg`, `.csv` | The study area of each city, with area, population and built-up share |
| `data/admin_areas.gpkg` | OpenStreetMap administrative area around each centre point (input of step 1) |
| `data/census_units.gpkg` | Five units whose population is corrected with the census, with the sources |
| `osm_completeness.csv` | Completeness of the OpenStreetMap roads by country |
| `land.geojson` | Land outline for the map of the cities |
| `results/city_metrics.csv` | **The metrics of every city** |
| `results/country_matrix.csv` | The 2 × 2 matrix of the 30 countries |
| `results/analysis_results.xlsx` | All tables, one sheet per table (T1 is Table 1, S1 is Table C1) |
| `table_headers.json` | Column names of the tables in `analysis_results.xlsx` |
| `results/local_coefficients.csv` | GWR coefficients and t-values of every city |
| `results/figures/` | The figures |

## Repeat the analysis

Python 3.13 was used. Install the packages:

    python -m pip install -r requirements.txt

**Tables only.** After the HDI values are added, no download is needed:

    python step3_analysis.py

**From the beginning.** Save these two rasters (GHSL R2023A, epoch 2025, 1 km) in this folder first. They are too large
for this repository:

- Population, 284 MB: <https://jrc-ghsl.s3.amazonaws.com/ghs-pop/r2023a/54009/1000m/2025/GHS_POP_E2025_GLOBE_R2023A_54009_1000_V1_0.tif>
- Built-up surface, 135 MB: <https://jrc-ghsl.s3.amazonaws.com/ghs-built-s/r2023a/54009/1000m/2025/GHS_BUILT_S_E2025_GLOBE_R2023A_54009_1000_V1_0.tif>

| Command | What it does | Time |
|---|---|---|
| `python step1_city_areas.py` | Finds the area of each city | minutes |
| `python step2_streets.py --test` | Streets and metrics of the three smallest cities, as a test | minutes |
| `python step2_streets.py` | Streets, City2Graph graph and metrics of all cities | hours |
| `python step3_analysis.py` | All tables | minutes |
| `python step4_figures.py` | All figures (needs the City2Graph files of step 2) | minutes |

Step 2 skips cities that are already in `results/city_metrics.csv`. Rename that file first to download all cities again.
It writes the City2Graph nodes and edges of each city to `results/city2graph` (GeoPackage). These files take about 2.4 GB
and are therefore not in this repository. OpenStreetMap changes every day, so a new download gives slightly different values.

## Columns of `results/city_metrics.csv`

| Column | Meaning |
|---|---|
| `hdi_tier` | HDI tier of the country |
| `area_km2` | Area of the city |
| `intersection_density` | Nodes where three or more streets meet, per km² |
| `network_redundancy` | Average number of streets per node |
| `dead_end_pct` | Nodes with one street, in percent of all nodes |
| `avg_street_length_m` | Average length of a street between two nodes, each street counted once |
| `n_nodes`, `n_intersections`, `n_dead_ends`, `n_streets`, `street_length_km` | The counts and lengths behind the metrics |
| `nodes_where_counts_differ` | Nodes where City2Graph and OSMnx count the streets differently |
| `population`, `pop_density` | GHS-POP 2025 in the same area (census in the five units of `data/census_units.gpkg`) |
| `built_up_km2`, `intersection_density_built_up` | Built-up surface, and intersections per km² of it |
| `nodes_kept_pct` | Nodes left after small unconnected pieces were removed |
| `mapped_cells_pct` | 1 km cells of the city with at least one node |
| `osm_id` | OpenStreetMap relation (R) or way (W) of the administrative area |
| `run_date`, `osmnx_version`, `city2graph_version`, `boundary_version` | Record of the calculation |

## Figures

| File in `results/figures` | Figure |
|---|---|
| `image1.png` | Figure 1, study cities |
| `image2.png` | Figure 2, framework |
| `image3.png` | Figure 3, Delhi in three layers |
| `image64.png` | Figure 4, four networks at the same scale |
| `image65.png` | Figure 5, the 2 × 2 matrix |
| `image4.png` to `image21.png` | Appendix A, street networks of 18 cities. Not included here because the titles give HDI values; see the paper |
| `image22.png` | Appendix B, legend of the radial charts |
| `image25.png` to `image63.png` | Appendix B, radial charts |

## Licence

The code is under the MIT licence (`LICENSE`). The data keep the licences of their sources, see `DATA_SOURCES.md`.
