"""
STEP 2. Streets, City2Graph structure and metrics inside the area of each city.

    python step2_streets.py --test         the 3 smallest cities, to check that everything works
    python step2_streets.py                all 300 cities

The areas come from step 1 (data/city_areas_300.gpkg). For each city
  1. OSMnx downloads the drivable streets inside the area.
  2. City2Graph turns them into a graph of nodes (junctions, dead ends) and edges (streets, each counted once).
  3. The metrics are calculated from the City2Graph graph.
  4. Population and built-up area are summed inside the same area.

It writes results/city_metrics.csv after every city, and the City2Graph nodes and edges of each city in
results/city2graph (GeoPackage, opens in QGIS). Stop it at any time with Ctrl+C and start it again: finished cities
are skipped, failed ones are tried again, and a city whose area changed in step 1 is redone.

Options
    --graphs figures    save the nodes and edges only of the cities drawn in the figures (saves about 3 GB of disk)
"""
import argparse
import os
import re
import sys
import time
import unicodedata
import warnings
from hashlib import sha1
from importlib.metadata import version

import city2graph as c2g
import geopandas as gpd
import networkx as nx
import numpy as np
import osmnx as ox
import pandas as pd
import rasterio
import shapely

from common import AREAS, BUILT, CACHE, GRAPHS, HERE, MOLLWEIDE, OUT, POP, check_rasters
from common import METRICS_CSV as TABLE
from step1_city_areas import read, total

# cities drawn in the figures: Delhi (Figure 3), four extracts (Figure 4), 18 maps (Appendix A)
DRAWN = {"Delhi", "Am Timan", "Sylhet", "La Serena", "Gondar", "Sucre", "Pardubice", "Antsirabe", "Alexandria", "Dortmund", "Kayes",
         "Kolkata", "Naples", "Chimoio", "Palembang", "Fukuoka", "Dosso", "Tangier", "Wrocław",
         "Fez", "Bandung", "N'Djamena"}

# City2Graph warns that centroids are inexact in degrees; the nodes here are points, so nothing is affected
warnings.filterwarnings("ignore", message="Geometry is in a geographic CRS")


# ---------------------------------------------------------------- 1. OSMnx
def download(boundary):
    return ox.graph_from_polygon(boundary, network_type="drive", simplify=True, retain_all=True, truncate_by_edge=True)


# ---------------------------------------------------------------- 2. City2Graph
def build_city2graph(G):
    """OSMnx network -> City2Graph graph with one edge per street."""
    nodes, edges = ox.convert.graph_to_gdfs(ox.convert.to_undirected(G))
    nodes = nodes[["x", "y", "street_count", "geometry"]]
    edges = edges[[c for c in ("osmid", "name", "highway", "oneway", "length", "geometry") if c in edges]]
    H = c2g.gdf_to_nx(nodes, edges, multigraph=True, directed=False)
    for n in H.nodes:
        H.nodes[n]["streets"] = H.degree(n)  # counted before the cut, so the edge of the city makes no dead ends
    return H


def drop_fragments(H):
    """Leave out pieces of street that are cut off from the network (under 1% of the nodes each)."""
    keep = [p for p in nx.connected_components(H) if len(p) >= 0.01 * H.number_of_nodes()]
    return H.subgraph(set().union(*keep))


def inside(H, boundary):
    ids = list(H.nodes)
    shapely.prepare(boundary)
    ok = shapely.contains_xy(boundary, [H.nodes[i]["x"] for i in ids], [H.nodes[i]["y"] for i in ids])
    return H.subgraph([i for i, k in zip(ids, ok) if k])


# ---------------------------------------------------------------- 3. metrics
def metrics(C, area_km2):
    """C: the part of the City2Graph graph inside the city."""
    if C.number_of_edges() == 0:
        raise ValueError("no streets inside the area")
    streets = np.array([C.nodes[n]["streets"] for n in C.nodes])
    osmnx_count = np.array([C.nodes[n]["street_count"] for n in C.nodes])
    length = np.array([d["length"] for *_, d in C.edges(data=True)])
    return {
        "intersection_density": (streets >= 3).sum() / area_km2,
        "network_redundancy": streets.mean(),
        "dead_end_pct": 100 * (streets == 1).mean(),
        "avg_street_length_m": length.mean(),
        "n_nodes": len(streets),
        "n_intersections": int((streets >= 3).sum()),
        "n_dead_ends": int((streets == 1).sum()),
        "n_streets": len(length),
        "street_length_km": length.sum() / 1000,
        # City2Graph's count of streets at each node must equal OSMnx's own count
        "nodes_where_counts_differ": int((streets != osmnx_count).sum()),
    }


METRICS = ["intersection_density", "network_redundancy", "dead_end_pct", "avg_street_length_m", "n_nodes", "n_intersections",
           "n_dead_ends", "n_streets", "street_length_km", "nodes_where_counts_differ"]


# ---------------------------------------------------------------- 4. population and built-up surface
def mapped_cells_pct(C, boundary_m, pop):
    """Share of the city's 1 km cells with at least one node: a low value means streets missing from the map."""
    a, s, T = read(pop, boundary_m)
    x, y = [d["x"] for _, d in C.nodes(data=True)], [d["y"] for _, d in C.nodes(data=True)]
    pt = gpd.GeoSeries(gpd.points_from_xy(x, y), crs=4326).to_crs(MOLLWEIDE)
    row = np.floor((pt.y.values - T.f) / T.e).astype(int)
    col = np.floor((pt.x.values - T.c) / T.a).astype(int)
    has = np.zeros(a.shape, bool)
    has[row.clip(0, a.shape[0] - 1), col.clip(0, a.shape[1] - 1)] = True
    city = s >= min(0.5, s.max())
    return 100 * has[city].mean()


# ---------------------------------------------------------------- saving
def plain(text):
    text = unicodedata.normalize("NFKD", text).encode("ascii", "ignore").decode()
    return re.sub(r"[^A-Za-z0-9]+", "_", text).strip("_")


def save_graph(C, path):
    """Nodes and edges of the City2Graph graph, as two layers of a GeoPackage."""
    nodes, edges = c2g.nx_to_gdf(C)
    nodes[["streets", "geometry"]].rename_axis("osm_node").reset_index().to_file(path, layer="nodes", driver="GPKG")
    edges.index = edges.index.set_names(["from_node", "to_node", "street_key"][: edges.index.nlevels])
    edges = edges.reset_index()
    for c in ("osmid", "name", "highway", "oneway"):
        if c in edges:
            edges[c] = edges[c].map(lambda v: "; ".join(map(str, v)) if isinstance(v, (list, set, tuple)) else str(v))
    edges.to_file(path, layer="edges", driver="GPKG")


def write_csv(rows):
    pd.DataFrame(rows).sort_values("city_id").to_csv(TABLE + ".tmp", index=False, encoding="utf-8-sig")
    os.replace(TABLE + ".tmp", TABLE)


def add_people_and_built_up(r, pop, built, boundary_m):
    r["population"] = total(pop, boundary_m)
    r["pop_density"] = r["population"] / r["area_km2"]
    r["built_up_km2"] = total(built, boundary_m) / 1e6  # the raster holds m2 of built-up surface per cell
    r["intersection_density_built_up"] = r["n_intersections"] / r["built_up_km2"] if r["built_up_km2"] else np.nan


# ---------------------------------------------------------------- main
def main():
    p = argparse.ArgumentParser()
    p.add_argument("--test", action="store_true", help="only the 3 smallest cities")
    p.add_argument("--graphs", choices=["all", "figures"], default="all")
    a = p.parse_args()
    for s in (sys.stdout, sys.stderr):
        s.reconfigure(errors="replace")
    check_rasters()
    os.makedirs(GRAPHS, exist_ok=True)
    ox.settings.use_cache = True
    ox.settings.cache_folder = CACHE

    B = gpd.read_file(AREAS).set_index("city_id").geometry
    M = B.to_crs(MOLLWEIDE).make_valid()
    cities = pd.read_csv(os.path.join(HERE, "cities_300.csv"), encoding="utf-8-sig")
    if a.test:
        cities = cities[cities.city_id.isin(M.area.nsmallest(3).index)]
    pop = rasterio.open(POP)
    built = rasterio.open(BUILT)

    stamp = {i: sha1(g.wkb).hexdigest()[:12] for i, g in B.items()}
    rows = pd.read_csv(TABLE, encoding="utf-8-sig").to_dict("records") if os.path.exists(TABLE) else []
    rows = [r for r in rows if stamp.get(r["city_id"]) == r["boundary_version"]]
    for r in rows:
        add_people_and_built_up(r, pop, built, M[r["city_id"]])
    if rows:
        write_csv(rows)

    done = {r["city_id"] for r in rows}
    print(f"{len(cities)} cities, {cities.city_id.isin(done).sum()} already finished")
    failed = []
    for i, c in enumerate(cities.itertuples(), 1):
        if c.city_id in done:
            continue
        t = time.time()
        try:
            area = M[c.city_id].area / 1e6
            H = build_city2graph(download(B[c.city_id]))
            n_all = inside(H, B[c.city_id]).number_of_nodes()
            H = drop_fragments(H)
            C = inside(H, B[c.city_id])
            found = metrics(C, area) | {
                "nodes_kept_pct": 100 * C.number_of_nodes() / n_all,
                "mapped_cells_pct": mapped_cells_pct(C, M[c.city_id], pop),
            }
            if a.graphs == "all" or c.city in DRAWN:
                save_graph(C, os.path.join(GRAPHS, f"{plain(c.country)}_{plain(c.city)}.gpkg"))
            del H, C
            r = {
                "city_id": c.city_id, "country": c.country, "city": c.city, "latitude": c.latitude,
                "longitude": c.longitude, "hdi_tier": c.hdi_tier,
                "area_km2": area, **{k: found[k] for k in METRICS},
                "population": np.nan, "pop_density": np.nan, "built_up_km2": np.nan, "intersection_density_built_up": np.nan,
                "nodes_kept_pct": found["nodes_kept_pct"], "mapped_cells_pct": found["mapped_cells_pct"],
                "osm_id": c.osm_id,
            }
            add_people_and_built_up(r, pop, built, M[c.city_id])
            r |= {
                "run_date": time.strftime("%Y-%m-%d"), "osmnx_version": ox.__version__,
                "city2graph_version": version("city2graph"), "boundary_version": stamp[c.city_id],
            }
        except Exception as e:
            failed.append(f"{c.city}, {c.country}: {type(e).__name__}: {e}")
            print(f"[{i}/{len(cities)}] FAILED {failed[-1][:200]}")
            time.sleep(5)
            continue
        rows.append(r)
        write_csv(rows)
        print(f"[{i}/{len(cities)}] {c.city}, {c.country}: {r['n_nodes']:,} nodes in {area:,.0f} km2, {r['dead_end_pct']:.1f}% dead ends, "
              f"{time.time() - t:.0f} s")

    print(f"\n{len(rows)} cities saved in {TABLE}")
    if failed:
        print(f"{len(failed)} failed. Run the same command again to retry them:")
        print("\n".join("  " + f[:200] for f in failed))
    bad = [f"{r['city']}, {r['country']}" for r in rows if r["nodes_where_counts_differ"]]
    if bad:
        print("City2Graph and OSMnx count streets differently at some nodes in:", "; ".join(bad))


if __name__ == "__main__":
    main()
