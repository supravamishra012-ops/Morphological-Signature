"""
STEP 1. The study area of each of the 300 cities: the city itself.

    python step1_city_areas.py

One rule for all cities. The area of a city is the continuous urban settlement around its centre point:
  1. A 1 km cell belongs to a city if it has at least 1,500 people (GHS-POP 2025, the density threshold of an urban
     centre in the Degree of Urbanisation) and at least 5% of it is built up (GHS-BUILT-S 2025). The second condition
     leaves out densely populated farmland.
  2. The cells that touch each other and contain the centre point form the city. If the centre point lies in a cell
     with few residents (offices, shops, a harbour), cells with at least 20% built-up surface count as well.
  3. Holes are filled and the outline is smoothed: a cell is added when at least 5 of the 8 cells around it belong to
     the city.
  4. The city ends at the OpenStreetMap administrative area that contains its centre point (data/admin_areas.gpkg).
     This only separates neighbouring cities that have grown together.

The population raster is wrong for a few administrative units: their total differs from the official census by more than
a factor of two. These units are in data/census_units.gpkg, with the census count, its source and the population of
2025 (census count x growth of the national population since the census, UN World Population Prospects 2024). Inside
such a unit, the official population is spread over the cells in proportion to their built-up surface, the principle by
which GHS-POP itself spreads census counts. The rule above and step 2 use the corrected cells.

It writes, in the folder data
  city_areas_300.gpkg    the areas (opens in QGIS)
  city_areas_300.csv     area, population and built-up share of every city
"""
import functools
import os
import sys

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.features import rasterize, shapes
from rasterio.windows import Window, from_bounds
from scipy import ndimage
from shapely.geometry import box, shape
from shapely.ops import unary_union

from common import ADMIN, AREA_TABLE, AREAS, BUILT, CENSUS_UNITS, HERE, MOLLWEIDE, POP, check_rasters

MIN_DENSITY = 1500  # people per km2
MIN_BUILT = 0.05  # built-up share of a cell
MIN_BUILT_ONLY = 0.20  # built-up share of cells with few residents, used only where the centre is in such a cell
MIN_PEOPLE = 5000  # people in the settlement
MAX_KM = 5  # the settlement must begin within this distance of the centre point
HALF = 150  # cells read each way around the centre point


def share_inside(geom, transform, size, fine=5):
    """Share of each raster cell that lies inside the polygon (each cell is tested at 5 x 5 points)."""
    t = transform * transform.scale(1 / fine)
    a = rasterize([geom], out_shape=(size[0] * fine, size[1] * fine), transform=t, fill=0, default_value=1)
    return a.reshape(size[0], fine, size[1], fine).mean(axis=(1, 3))


def raw_values(raster, window):
    a = raster.read(1, window=window, boundless=True, fill_value=0).astype(float)
    if raster.nodata is not None:
        a[a == raster.nodata] = 0
    a[(a < 0) | ~np.isfinite(a)] = 0
    return a


@functools.lru_cache(None)
def corrections():
    """Outline of each census unit and its official number of people per m2 of built-up surface."""
    units = gpd.read_file(CENSUS_UNITS)
    outlines = units.geometry.to_crs(MOLLWEIDE).make_valid()
    with rasterio.open(BUILT) as built:
        return [(g, r.official_2025 / total(built, g)) for r, g in zip(units.itertuples(), outlines)]


def values(raster, window):
    """Raster values. Inside a census unit, the official population is spread over the built-up surface."""
    a = raw_values(raster, window)
    if os.path.basename(raster.name) != os.path.basename(POP):
        return a
    T = raster.window_transform(window)
    frame = box(T.c, T.f + T.e * a.shape[0], T.c + T.a * a.shape[1], T.f)
    for unit, people_per_m2 in corrections():
        if unit.intersects(frame):
            x0, y0, x1, y1 = frame.bounds
            with rasterio.open(BUILT) as built:
                m2 = raw_values(built, from_bounds(x0, y0, x1, y1, built.transform).round_offsets().round_lengths())
            s = share_inside(unit, T, a.shape)
            a = a * (1 - s) + m2 * s * people_per_m2
    return a


def read(raster, geom):
    """Raster values, the share of each cell inside a polygon in the raster's projection, and the grid."""
    x0, y0, x1, y1 = geom.bounds
    w = from_bounds(x0 - 1000, y0 - 1000, x1 + 1000, y1 + 1000, raster.transform)
    r0, c0 = int(np.floor(w.row_off)), int(np.floor(w.col_off))
    w = Window(c0, r0, int(np.ceil(w.width)) + 1, int(np.ceil(w.height)) + 1)
    a, T = values(raster, w), raster.window_transform(w)
    return a, share_inside(geom, T, a.shape), T


def total(raster, geom):
    a, s, _ = read(raster, geom)
    return float((a * s).sum())


def joined(cells_ok, inside, people):
    """The group of joined cells at the centre point, or else the most populous one that begins within MAX_KM."""
    label, n = ndimage.label(cells_ok & (inside > 0))  # cells joined by a side
    if n == 0:
        return None
    k = np.arange(1, n + 1)
    size = ndimage.sum(people * inside, label, k)
    r, c = np.mgrid[0 : people.shape[0], 0 : people.shape[1]]
    start = ndimage.minimum(np.hypot(r - HALF, c - HALF), label, k)
    here = label[HALF, HALF]
    if here and size[here - 1] >= MIN_PEOPLE:
        best = here - 1
    else:
        near = (size >= MIN_PEOPLE) & (start <= MAX_KM)
        if not near.any():
            return None
        best = np.where(near, size, -1).argmax()
    return label == best + 1, float(start[best])


def city_area(pop, built, admin, x, y):
    """Polygon of the city at the point x, y; distance of the point from it in cells; rule used."""
    row, col = pop.index(x, y)
    w = Window(col - HALF, row - HALF, 2 * HALF + 1, 2 * HALF + 1)
    T = pop.window_transform(w)
    people, share = values(pop, w), values(built, w) / 1e6
    inside = share_inside(admin, T, people.shape)
    urban, rule = (people >= MIN_DENSITY) & (share >= MIN_BUILT), "population and built-up"
    found = joined(urban, inside, people)
    if found is None or found[1] > 0:
        rule = "centre in a cell with few residents"
        found = joined(urban | (share >= MIN_BUILT_ONLY), inside, people)
    if found is None:
        raise ValueError(f"no settlement of {MIN_PEOPLE:,} people within {MAX_KM} km of the centre point")
    cells = ndimage.binary_fill_holes(found[0])
    ring = np.array([[1, 1, 1], [1, 0, 1], [1, 1, 1]])
    for _ in range(50):
        new = cells | ((ndimage.convolve(cells.astype(int), ring, mode="constant") >= 5) & (inside > 0))
        if (new == cells).all():
            break
        cells = new
    cells = ndimage.binary_fill_holes(cells)
    outline = unary_union([shape(g) for g, v in shapes(cells.astype("uint8"), mask=cells, transform=T) if v])
    poly = outline.intersection(admin)
    if poly.geom_type == "GeometryCollection":
        poly = unary_union([g for g in poly.geoms if g.geom_type in ("Polygon", "MultiPolygon")])
    return poly, found[1], rule


def main():
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(errors="replace")
    check_rasters()
    cities = pd.read_csv(os.path.join(HERE, "cities_300.csv"), encoding="utf-8-sig")
    admin = gpd.read_file(ADMIN).set_index("city_id").geometry.to_crs(MOLLWEIDE).make_valid()
    pop, built = rasterio.open(POP), rasterio.open(BUILT)
    for r in gpd.read_file(CENSUS_UNITS).itertuples():
        print(f"Population from the census of {r.census_year}: {r.unit}, {r.official_2025:,} people in 2025")
    move = Transformer.from_crs(4326, MOLLWEIDE, always_xy=True).transform
    rows, polys = [], []
    for c in cities.itertuples():
        p, km, rule = city_area(pop, built, admin[c.city_id], *move(c.longitude, c.latitude))
        area, people = p.area / 1e6, total(pop, p)
        rows.append({
            "city_id": c.city_id, "country": c.country, "city": c.city, "osm_id": c.osm_id, "area_km2": area,
            "population": people, "pop_density": people / area, "built_up_pct": 100 * total(built, p) / 1e6 / area,
            "km_from_centre_point": km, "rule": rule,
        })
        polys.append(p)
    d = pd.DataFrame(rows)
    g = gpd.GeoDataFrame(d[["city_id", "country", "city"]], geometry=polys, crs=MOLLWEIDE)
    pairs = gpd.sjoin(g, g, predicate="intersects").query("city_id_left < city_id_right")
    shared = [(a, b, polys[i].intersection(polys[j]).area / 1e6) for i, j, a, b in
              zip(pairs.index, pairs.index_right, pairs.city_left, pairs.city_right)]
    shared = [x for x in shared if x[2] > 0.01]
    g["geometry"] = g.geometry.to_crs(4326).make_valid()
    g.set_geometry("geometry").set_crs(4326, allow_override=True).to_file(AREAS, driver="GPKG")
    d.to_csv(AREA_TABLE, index=False, encoding="utf-8-sig")
    a = d.area_km2
    print(f"{len(d)} city areas saved in {AREAS}")
    print(f"Area: {a.min():,.0f} to {a.max():,.0f} km2, median {a.median():,.0f} km2")
    print("Areas shared by two cities:", "; ".join(f"{x} and {y} ({z:.1f} km2)" for x, y, z in shared) or "none")


if __name__ == "__main__":
    main()
