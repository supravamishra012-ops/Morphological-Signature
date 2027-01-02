"""Folders and files used by all steps."""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data")
OUT = os.path.join(HERE, "results")
GRAPHS = os.path.join(OUT, "city2graph")
ADMIN = os.path.join(DATA, "admin_areas.gpkg")  # OpenStreetMap administrative area around each centre point
AREAS = os.path.join(DATA, "city_areas_300.gpkg")  # the study area of each city, made by step 1
AREA_TABLE = os.path.join(DATA, "city_areas_300.csv")
METRICS_CSV = os.path.join(OUT, "city_metrics.csv")
CENSUS_UNITS = os.path.join(DATA, "census_units.gpkg")  # units whose population is corrected with the census
MOLLWEIDE = "ESRI:54009"  # equal-area projection of the rasters
POP = os.path.join(HERE, "GHS_POP_E2025_GLOBE_R2023A_54009_1000_V1_0.tif")
BUILT = os.path.join(HERE, "GHS_BUILT_S_E2025_GLOBE_R2023A_54009_1000_V1_0.tif")
CACHE = os.path.join(HERE, "cache")
GHSL = "https://jrc-ghsl.s3.amazonaws.com/{}/r2023a/54009/1000m/2025/{}"  # Joint Research Centre, European Commission


def check_rasters():
    """Stops with a clear message if a raster is missing."""
    missing = [(p, k) for p, k in ((POP, "ghs-pop"), (BUILT, "ghs-built-s")) if not os.path.exists(p)]
    if missing:
        lines = "\n".join("  " + GHSL.format(k, os.path.basename(p)) for p, k in missing)
        raise SystemExit(f"Download this file and save it in the folder {HERE}:\n{lines}")
