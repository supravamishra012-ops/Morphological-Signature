"""
STEP 4. All figures of the paper, drawn from the results of step 3 and the City2Graph files in results/city2graph.

    python step4_figures.py

Writes results/figures/image1.png ... image65.png.
    image1          Figure 1, study cities
    image2          Figure 2, framework
    image3          Figure 3, Delhi in three layers
    image64         Figure 4, four networks at the same scale
    image65         Figure 5, the 2 x 2 matrix of the countries
    image4 to 21    Appendix A, street networks of 18 cities
    image22 to 63   Appendix B, one radial chart per country (from image25), and their legend (image22)
"""
import logging
import os
import textwrap

import geopandas as gpd
import matplotlib
import numpy as np
import pandas as pd

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import FancyArrowPatch, Patch, Polygon, Rectangle
from matplotlib.transforms import Bbox
from pyproj import Transformer
from shapely import box as rectangle
from shapely.geometry import Polygon as ShapelyPolygon
from shapely.ops import unary_union

from common import AREAS, GRAPHS, HERE, OUT
from step2_streets import plain

TIERS = ["High", "Medium", "Low"]
FIG = os.path.join(OUT, "figures")
BLUE, RED, ORANGE = "#5B9BD5", "#C00000", "#F28E00"
TIER_COLOUR = {"High": "#1F5FA8", "Medium": "#D98A00", "Low": "#B5343C"}
TIER_MARK = {"High": "o", "Medium": "s", "Low": "^"}
TYPE = {"FC": ("#1B4F8A", "Fine, connected"), "FD": ("#A33B20", "Fine, dead ends"), "CC": ("#A9CBE8", "Coarse, connected"), "CD": ("#F3BFA0", "Coarse, dead ends")}
RING = [("ID", "Intersection density", "#4C9A6A"), ("NR", "Network redundancy", "#8F6BB3"), ("DE", "Dead-end ratio", "#E07B39"),
        ("AEL", "Average edge length", "#7F7F7F"), ("PD", "Population density", "#C2477F"), ("HDI", "HDI", "#B8A000")]
MAPS = {4: ("Chad", "Am Timan"), 5: ("Bangladesh", "Sylhet"), 6: ("Chile", "La Serena"), 7: ("Ethiopia", "Gondar"),
        8: ("Bolivia", "Sucre"), 9: ("Czech Republic", "Pardubice"), 10: ("Madagascar", "Antsirabe"), 11: ("Egypt", "Alexandria"),
        12: ("Germany", "Dortmund"), 13: ("Mali", "Kayes"), 14: ("India", "Kolkata"), 15: ("Italy", "Naples"),
        16: ("Mozambique", "Chimoio"), 17: ("Indonesia", "Palembang"), 18: ("Japan", "Fukuoka"), 19: ("Niger", "Dosso"),
        20: ("Morocco", "Tangier"), 21: ("Poland", "Wrocław")}
CHARTS = {25: "Chad", 26: "Bangladesh", 27: "Chile", 28: "Ethiopia", 29: "Bolivia", 30: "Czech Republic", 34: "Madagascar",
          35: "Egypt", 36: "Germany", 37: "Mali", 38: "India", 39: "Italy", 43: "Mozambique", 44: "Indonesia", 45: "Japan",
          46: "Niger", 47: "Morocco", 48: "Poland", 52: "Nigeria", 53: "Nicaragua", 54: "Saudi Arabia", 55: "Pakistan",
          56: "Philippines", 57: "South Korea", 58: "Tanzania", 59: "South Africa", 60: "Spain", 61: "Uganda", 62: "Vietnam",
          63: "United Arab Emirates"}
# Figure 4: one city for each combination of grain and connectivity
EXTRACTS = {"FC": ("Morocco", "Fez"), "FD": ("Indonesia", "Bandung"), "CC": ("Chad", "N'Djamena"), "CD": ("Germany", "Dortmund")}
LEGENDS = [22]
logging.getLogger("matplotlib.font_manager").setLevel(logging.ERROR)
plt.rcParams.update({"font.family": ["Arial", "Liberation Sans", "DejaVu Sans"], "font.size": 8, "savefig.dpi": 400, "svg.fonttype": "none"})


def save(fig, n):
    fig.savefig(os.path.join(FIG, f"image{n}.png"), facecolor="white")
    plt.close(fig)


def network(country, city, r):
    """Streets, nodes, street counts and the boundary, in km east and north of the middle of the city, and half its size."""
    path = os.path.join(GRAPHS, f"{plain(country)}_{plain(city)}.gpkg")
    b = gpd.read_file(AREAS).set_index("city_id").geometry.loc[[r.city_id]]
    x0, y0, x1, y1 = b.total_bounds
    crs = f"+proj=aeqd +lat_0={(y0 + y1) / 2} +lon_0={(x0 + x1) / 2} +units=km +datum=WGS84"
    n = gpd.read_file(path, layer="nodes").to_crs(crs)
    e = gpd.read_file(path, layer="edges", columns=["from_node"]).to_crs(crs)
    b = b.to_crs(crs).iloc[0]
    rings = [np.asarray(g.exterior.coords)[:, :2] for g in getattr(b, "geoms", [b])]
    size = np.abs(np.vstack(rings)).max(axis=0)
    return [np.asarray(g.coords)[:, :2] for g in e.geometry], np.c_[n.geometry.x, n.geometry.y], n.streets.values, rings, size


def round_km(x):
    """The largest round length not above x."""
    return max(v for v in (0.5, 1, 2, 5, 10, 20, 50, 100, 200, 500) if v <= max(x, 0.5))


# ---------------------------------------------------------------- Figure 1
def figure_1(d):
    to = Transformer.from_crs(4326, "+proj=robin +units=km", always_xy=True).transform
    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    fig.subplots_adjust(0, 0, 1, 1)
    lat = np.linspace(-90, 90, 181)
    edge = np.r_[np.c_[np.full(181, -180), lat], np.c_[np.full(181, 180), lat[::-1]]]
    ax.fill(*to(edge[:, 0], edge[:, 1]), fc="#F2F6FA", ec="#9AA5B1", lw=0.6)
    land = gpd.read_file(os.path.join(HERE, "land.geojson"))
    for g in land.geometry:
        for p in getattr(g, "geoms", [g]):
            c = np.asarray(p.exterior.coords)
            ax.fill(*to(c[:, 0].clip(-179.99, 179.99), c[:, 1]), fc="#E3E1DA", ec="#B9B6AC", lw=0.3)
    size = lambda p: 4 + p / 420
    for t in ["Low", "Medium", "High"]:
        s = d[d.tier == t]
        x, y = to(s.longitude.values, s.latitude.values)
        ax.scatter(x, y, s=size(s.PD), marker=TIER_MARK[t], fc=TIER_COLOUR[t], ec="white", lw=0.3, alpha=0.75, zorder=3)
    ax.set_aspect("equal")
    ax.axis("off")
    h = [plt.scatter([], [], s=28, marker=TIER_MARK[t], fc=TIER_COLOUR[t], ec="white", lw=0.3,
                     label=f"{t} HDI (median {d[d.tier == t].PD.median():,.0f} people per km²)") for t in TIERS]
    a = ax.legend(handles=h, loc="lower left", bbox_to_anchor=(0.0, 0.0), fontsize=7, frameon=True, framealpha=0.9, edgecolor="none", title="HDI tier, 100 cities each", title_fontsize=7, alignment="left")
    ax.add_artist(a)
    h = [plt.scatter([], [], s=size(v), marker="o", fc="#8A8A8A", ec="white", lw=0.3, label=f"{v:,}") for v in (3000, 10000, 30000)]
    ax.legend(handles=h, loc="lower right", fontsize=7, frameon=True, framealpha=0.9, edgecolor="none", title="People per km²\nin the city area", title_fontsize=7, labelspacing=0.9, borderpad=0.7)
    save(fig, 1)


# ---------------------------------------------------------------- Figure 2
def figure_2():
    fig, ax = plt.subplots(figsize=(8.6, 5.5))
    fig.subplots_adjust(0, 0, 1, 1)
    ax.set(xlim=(0, 86), ylim=(0, 55))
    ax.axis("off")
    shade = "#EEF3F8"

    def box(x, y, w, h, title, body="", fc="white"):
        ax.add_patch(Rectangle((x, y), w, h, fc=fc, ec="black", lw=0.8))
        lines = [(t, "bold") for t in title.split("\n") if t] + [(b, "normal") for b in body.split("\n") if b]
        for i, (t, k) in enumerate(lines):
            ax.text(x + w / 2, y + h / 2 + (len(lines) - 1) * 0.85 - i * 1.7, t, ha="center", va="center", fontsize=8.4, fontweight=k)

    def arrow(a, b):
        ax.add_patch(FancyArrowPatch(a, b, arrowstyle="-|>", mutation_scale=9, lw=0.9, color="black", shrinkA=0, shrinkB=0))

    box(3, 49.8, 80, 4.6, "Objective", "How far does the form of a city's street network follow human development, population density or the country?", shade)
    arrow((14.5, 49.8), (14.5, 47.5))
    box(3, 38.7, 23, 8.8, "Data", "300 cities in 30 countries\nArea: the city itself\nHDI, population density (GHS-POP)\nStreets (OSM)")
    box(29.5, 38.7, 27, 8.8, "Street graph (OSMnx, City2Graph)", "Nodes: junctions and dead ends\nEdges: streets\nGrain: intersection density, edge length\nConnectivity: redundancy, dead-end ratio")
    box(60, 38.7, 23, 8.8, "Network morphological maps", "(Section 4)\nWhat do the networks look like,\nand which contrasts do the\nfour metrics measure?")
    arrow((26, 43.1), (29.5, 43.1))
    arrow((56.5, 43.1), (60, 43.1))
    for x, w, t in ((3, 23, "Step and method"), (29.5, 27, "Question: why the step is done"), (60, 23, "Result passed on")):
        ax.text(x + w / 2, 34.7, t, ha="center", va="center", fontsize=8.4, fontstyle="italic")
    steps = [("1 Association", "Spearman correlation,\ntwo-way ANOVA", "Which metrics are associated with\nHDI and population density?", "Metrics that change with each\nof the two variables"),
             ("2 Level of variation", "CV, ICC", "Do cities differ more within\nor between countries?", "Whether the country is the\nunit to compare"),
             ("3 Explanation", "OLS, multilevel model, GWR", "What do HDI and density explain together,\nand is it the same in all tiers and regions?", "What is left to the country,\nand where it differs")]
    for i, (t, m, q, r) in enumerate(steps):
        y = 27.6 - i * 7.6
        box(3, y, 23, 5.7, t, m)
        box(29.5, y, 27, 5.7, "", q)
        box(60, y, 23, 5.7, "", r)
        arrow((26, y + 2.85), (29.5, y + 2.85))
        arrow((56.5, y + 2.85), (60, y + 2.85))
        if i < 2:
            arrow((14.5, y), (14.5, y - 1.9))
        ax.plot([83, 84.8], [y + 2.85] * 2, color="black", lw=0.9)
    ax.plot([71.5, 71.5, 1.2, 1.2], [38.7, 36.6, 36.6, 30.45], color="black", lw=0.9)
    arrow((1.2, 30.45), (3, 30.45))
    ax.plot([84.8, 84.8], [30.45, 5.2], color="black", lw=0.9)
    arrow((84.8, 5.2), (83, 5.2))
    box(3, 1.2, 80, 8, "Synthesis: 2 × 2 matrix of the 30 countries (Section 5.4)", "Grain (fine or coarse) × connectivity (connected or many dead ends), read against HDI and population density\n"
        "Answer to the objective: what the morphological signature follows, and which countries share the same form", shade)
    save(fig, 2)


# ---------------------------------------------------------------- Figure 3
def figure_3(d):
    r = d[(d.country == "India") & (d.city == "Delhi")].iloc[0]
    lines, xy, k, rings, half = network("India", "Delhi", r)
    f = 10 / half.max()  # drawn at 10 units from the middle to the edge
    flat = lambda p, z: np.c_[f * p[:, 0], 0.42 * f * p[:, 1] + z]
    fig, ax = plt.subplots(figsize=(5.35, 5.6))
    fig.subplots_adjust(0, 0, 1, 1)
    gap = 10.6
    w = f * half[0]
    for i, (name, note) in enumerate([("Streets", f"{r.n_streets:,.0f} edges"), ("Intersections", f"{r.n_intersections:,.0f} nodes with\n3 or more streets"),
                                      ("Dead ends", f"{r.n_dead_ends:,.0f} nodes\nwith 1 street")]):
        z = i * gap
        for q in rings:
            ax.add_patch(Polygon(flat(q, z), fc="white", ec="black", lw=0.8, zorder=3 * i))
        if i == 0:
            ax.add_collection(LineCollection([flat(l, z) for l in lines], colors=BLUE, lw=0.15, zorder=1, rasterized=True))
        else:
            q = flat(xy[(k >= 3) if i == 1 else (k == 1)], z)
            ax.scatter(q[:, 0], q[:, 1], s=0.12 if i == 1 else 0.3, c=RED if i == 1 else ORANGE, lw=0, zorder=3 * i + 1, rasterized=True)
        ax.text(-11, z + 0.9, name, ha="right", va="center", fontsize=9, fontweight="bold")
        ax.text(-11, z - 0.1, note, ha="right", va="top", fontsize=8, linespacing=1.15)
        if i:
            for x in (-w, w):
                ax.plot([x, x], [z - gap, z], color="#8A8A8A", lw=0.6, ls=(0, (3, 3)), zorder=0)
    bar = round_km(0.6 * half.max())
    ax.plot([-5, -5 + bar * f], [-5.9, -5.9], color="black", lw=2)
    ax.text(-5 + bar * f / 2, -6.3, f"{bar:g} km (west to east)", ha="center", va="top", fontsize=8)
    ax.annotate("", (6, -5.0), (6, -7.1), arrowprops=dict(arrowstyle="-|>", color="black", lw=1))
    ax.text(6.5, -6.1, "North", ha="left", va="center", fontsize=8)
    ax.set(xlim=(-19.6, 10.6), ylim=(-7.9, 2 * gap + 5))
    ax.axis("off")
    save(fig, 3)


# ---------------------------------------------------------------- Figure 4
SIDE = 2  # km, width and height of the extracts


def typical_window(xy, k, r, rings):
    """Lower left corner of the 2 x 2 km square inside the city whose two metrics are closest to those of the whole city."""
    area = unary_union([ShapelyPolygon(q) for q in rings])
    x0, y0, x1, y1 = area.bounds
    best = (np.inf, None)
    for x in np.arange(x0, x1 - SIDE, 0.5):
        for y in np.arange(y0, y1 - SIDE, 0.5):
            if not area.contains(rectangle(x, y, x + SIDE, y + SIDE)):
                continue
            here = (xy[:, 0] >= x) & (xy[:, 0] < x + SIDE) & (xy[:, 1] >= y) & (xy[:, 1] < y + SIDE)
            if here.any():
                off = abs(np.log(max((k[here] >= 3).sum(), 1) / SIDE**2 / r.ID)) + abs(100 * (k[here] == 1).mean() - r.DE) / 10
                best = min(best, (off, (x, y)))
    return best[1]


def figure_4(d):
    fig = plt.figure(figsize=(6.3, 7.35))
    text = {"FC": "Fine, connected", "FD": "Fine, many dead ends", "CC": "Coarse, connected", "CD": "Coarse, many dead ends"}
    for i, (q, (country, city)) in enumerate(EXTRACTS.items()):
        r = d[(d.country == country) & (d.city == city)].iloc[0]
        lines, xy, k, rings, _ = network(country, city, r)
        x, y = typical_window(xy, k, r, rings)
        ax = fig.add_axes([0.012 + 0.5 * (i % 2), 0.565 - 0.5 * (i // 2), 0.476, 0.476 * 6.3 / 7.35])
        ax.add_collection(LineCollection([l - (x, y) for l in lines], colors=BLUE, lw=0.9))
        p = xy - (x, y)
        ax.scatter(*p[k >= 3].T, s=5, c=RED, lw=0, zorder=2)
        ax.scatter(*p[k == 1].T, s=11, c=ORANGE, marker="s", lw=0, zorder=3)
        ax.set(xlim=(0, SIDE), ylim=(0, SIDE), xticks=[], yticks=[])
        top = 0.565 - 0.5 * (i // 2)
        fig.text(0.012 + 0.5 * (i % 2), top - 0.012, f"({'abcd'[i]}) {text[q]}: {city}, {country}", ha="left", va="top", fontsize=8.5, fontweight="bold")
        fig.text(0.012 + 0.5 * (i % 2), top - 0.031, f"{r.ID:.0f} intersections per km², streets of {r.AEL:.0f} m\n{r.DE:.0f}% dead ends, {r.NR:.2f} streets per node", ha="left", va="top", fontsize=8, linespacing=1.2)
        if i == 3:
            ax.plot([1.42, 1.92], [0.07, 0.07], color="black", lw=2.5, zorder=5)
            ax.text(1.67, 0.1, "500 m", ha="center", va="bottom", fontsize=8, zorder=5, bbox=dict(fc="white", ec="none", pad=1, alpha=0.85))
    save(fig, 64)


# ---------------------------------------------------------------- Figure 5
def figure_5():
    m = pd.read_csv(os.path.join(OUT, "country_matrix.csv"), encoding="utf-8-sig")
    cx, cy = m.ID.median(), m.DE.median()
    fig, ax = plt.subplots(figsize=(6.5, 5.5))
    fig.subplots_adjust(0.085, 0.085, 0.985, 0.90)
    x0, x1, y0, y1 = m.ID.min() / 1.1, m.ID.max() * 1.13, m.DE.max() * 1.10, 2.2
    ax.set_xscale("log")
    ax.set(xlim=(x0, x1), ylim=(y0, y1))
    for a, b, c, e, colour in ((x0, cx, cy, y1, "#F1F5EC"), (cx, x1, cy, y1, "#E3EFF7"), (x0, cx, y0, cy, "#F7F2E8"), (cx, x1, y0, cy, "#F6EAEC")):
        ax.fill_between([a, b], c, e, color=colour, lw=0, zorder=0)
    ax.axvline(cx, color="black", lw=0.9, zorder=1)
    ax.axhline(cy, color="black", lw=0.9, zorder=1)
    size = lambda p: 14 + p / 130
    for t in TIERS:
        s = m[m.tier == t]
        ax.scatter(s.ID, s.DE, s=size(s.PD), marker=TIER_MARK[t], fc=TIER_COLOUR[t], ec="white", lw=0.5, zorder=3, label=f"{t} HDI")
    fig.canvas.draw()
    place_names(fig, ax, m, size)
    ticks = [v for v in (30, 40, 50, 60, 80, 100, 120, 150, 200) if x0 < v < x1]
    ax.set_xticks(ticks, [str(v) for v in ticks])
    ax.minorticks_off()
    ax.set_xlabel("Grain: mean intersection density (per km², log scale)     coarse → fine", fontsize=8.5)
    ax.set_ylabel("Connectivity: mean dead-end ratio (% of nodes)     many dead ends → connected", fontsize=8.5)
    for x, y, h, v, t in ((0.012, 0.985, "left", "top", "Coarse and connected"), (0.988, 0.985, "right", "top", "Fine and connected"),
                          (0.012, 0.015, "left", "bottom", "Coarse with many dead ends"), (0.988, 0.015, "right", "bottom", "Fine with many dead ends")):
        ax.text(x, y, t, transform=ax.transAxes, ha=h, va=v, fontsize=9.5, fontweight="bold")
    h = [plt.scatter([], [], s=34, marker=TIER_MARK[t], fc=TIER_COLOUR[t], ec="white", lw=0.5, label=f"{t} HDI") for t in TIERS]
    h += [plt.scatter([], [], s=size(v), marker="o", fc="#8A8A8A", ec="white", lw=0.5, label=f"{v:,} people per km²") for v in (5000, 20000)]
    fig.legend(handles=h, loc="upper center", ncol=5, fontsize=8, frameon=False, handletextpad=0.3, columnspacing=1.4, bbox_to_anchor=(0.535, 0.985))
    save(fig, 65)


def place_names(fig, ax, m, size):
    """Country names beside their marks, moved until they overlap neither each other nor a mark."""
    px = ax.transData.transform(m[["ID", "DE"]].values)
    rad = np.sqrt(size(m.PD.values)) / 2 * fig.dpi / 72
    marks = [Bbox.from_extents(x - r, y - r, x + r, y + r) for (x, y), r in zip(px, rad)]
    corner = [ax.transAxes.transform(p) for p in ((0, 0), (1, 1))]
    frame = Bbox(corner)
    w, h = frame.width, frame.height
    taken = [Bbox.from_extents(frame.x0, frame.y1 - 0.045 * h, frame.x0 + 0.31 * w, frame.y1), Bbox.from_extents(frame.x1 - 0.29 * w, frame.y1 - 0.045 * h, frame.x1, frame.y1),
             Bbox.from_extents(frame.x0, frame.y0, frame.x0 + 0.38 * w, frame.y0 + 0.045 * h), Bbox.from_extents(frame.x1 - 0.36 * w, frame.y0, frame.x1, frame.y0 + 0.045 * h)]
    lines = [ax.transData.transform((m.ID.median(), m.DE.median()))]
    for i in np.argsort([-sum(np.hypot(*(px - p).T) < 60) for p in px]):
        best = None
        for gap in (1, 5, 10, 16, 24):
            for a in np.radians([0, 180, 35, -35, 145, -145, 90, -90, 65, -65, 115, -115]):
                c, s = np.cos(a), np.sin(a)
                x, y = px[i] + (rad[i] + gap) * np.array([c, s])
                t = ax.annotate(m.country[i] + ("*" if m.stable[i] < 0.7 else ""), ax.transData.inverted().transform((x, y)), fontsize=8, zorder=5,
                                ha="left" if c > 0.2 else "right" if c < -0.2 else "center", va="bottom" if s > 0.8 else "top" if s < -0.8 else "center")
                b = t.get_window_extent(fig.canvas.get_renderer())
                cost = sum(b.overlaps(o) for o in taken) * 3 + sum(b.overlaps(o) for j, o in enumerate(marks) if j != i) * 3 + gap / 30
                cost += 2 * (b.x0 < lines[0][0] < b.x1) + 2 * (b.y0 < lines[0][1] < b.y1) + 9 * (b.x0 < frame.x0 + 2 or b.x1 > frame.x1 - 2 or b.y0 < frame.y0 or b.y1 > frame.y1)
                if best is None or cost < best[0]:
                    if best:
                        best[1].remove()
                    best = (cost, t, b, (x, y), gap)
                else:
                    t.remove()
            if best[0] < 1:
                break
        taken.append(best[2])
        if best[4] >= 10:
            a, b = ax.transData.inverted().transform([px[i], best[3]])
            ax.plot([a[0], b[0]], [a[1], b[1]], color="#7A7A7A", lw=0.5, zorder=2)


# ---------------------------------------------------------------- Appendix A
def city_map(d, n, country, city):
    r = d[(d.country == country) & (d.city == city)].iloc[0]
    lines, xy, k, rings, half = network(country, city, r)
    R = 1.03 * half.max()
    fig = plt.figure(figsize=(2.15, 2.75))
    ax = fig.add_axes([0.01, 0.175, 0.98, 0.93 * 2.15 / 2.75])
    for q in rings:
        ax.plot(q[:, 0], q[:, 1], color="#8A8A8A", lw=0.6)
    ax.add_collection(LineCollection(lines, colors=BLUE, lw=0.3))
    s = np.clip(900 / max(len(xy), 1), 0.12, 1.4)
    ax.scatter(*xy[k >= 3].T, s=s, c=RED, lw=0, zorder=2)
    ax.scatter(*xy[k == 1].T, s=s * 1.6, c=ORANGE, lw=0, zorder=3)
    ax.set(xlim=(-R, R), ylim=(-R, R))
    ax.set_aspect("equal")
    ax.axis("off")
    bar = round_km(0.6 * R)
    b = fig.add_axes([0.01, 0.12, 0.98, 0.055])
    b.set(xlim=ax.get_xlim(), ylim=(0, 1))
    b.axis("off")
    width = 0.93 / 0.98  # the map is drawn a little narrower than this strip
    b.plot([-bar * width, 0], [0.5, 0.5], color="black", lw=1.5)
    b.text(0.05 * R, 0.5, f"{bar:g} km", ha="left", va="center", fontsize=7)
    fig.text(0.5, 0.985, f"{city}, {country}", ha="center", va="top", fontsize=8, fontweight="bold")
    fig.text(0.5, 0.925, f"HDI {r.HDI:.3f}; {r.area_km2:,.0f} km²", ha="center", va="top", fontsize=7)
    fig.text(0.5, 0.115, f"{r.n_intersections:,.0f} intersections", ha="center", va="top", fontsize=7, color=RED)
    fig.text(0.5, 0.062, f"{r.n_dead_ends:,.0f} dead ends ({r.DE:.0f}% of nodes)", ha="center", va="top", fontsize=7, color="#A85F00")
    save(fig, n)


# ---------------------------------------------------------------- Appendix B
def radial_chart(d, n, country, lim):
    s = d[d.country == country].sort_values("city_id")
    fig = plt.figure(figsize=(2.3, 2.67))
    ax = fig.add_axes([0.14, 0.09, 0.72, 0.72 * 2.3 / 2.67], projection="polar")
    ax.set_theta_zero_location("N")
    ax.set_theta_direction(-1)
    w = 2 * np.pi / 10
    for i, r in enumerate(s.itertuples()):
        t = i * w
        for j, (m, _, c) in enumerate(RING):
            ax.bar(t, 0.92, w * 0.86, bottom=1.2 + j, color="#EFEFEF", lw=0)
            v = (getattr(r, m) - lim[m][0]) / (lim[m][1] - lim[m][0])
            ax.bar(t, 0.92 * v, w * 0.86, bottom=1.2 + j, color=c, lw=0)
        ax.bar(t, 0.9, w * 0.86, bottom=7.35, color=TYPE[r.type][0], ec="#7A8794", lw=0.4)
        deg = np.degrees(t)
        label = "\n".join(textwrap.wrap(r.city.split("(")[0].strip(), 10, break_long_words=False))
        rot = -deg if deg < 90 or deg > 270 else 180 - deg
        ax.text(t, 9.45, label, ha="center", va="center", rotation=rot, fontsize=7, linespacing=1.0)
    ax.set_ylim(0, 8.3)
    ax.axis("off")
    fig.text(0.5, 0.99, country, ha="center", va="top", fontsize=8, fontweight="bold")
    fig.text(0.5, 0.925, f"{s.tier.iloc[0]} HDI", ha="center", va="top", fontsize=7, color=TIER_COLOUR[s.tier.iloc[0]])
    save(fig, n)


def legend_strip(n):
    """One legend for all charts of Appendix B, as wide as the page."""
    fig = plt.figure(figsize=(8.8, 0.5))
    rows = [("Rings, from the centre outward:", [(c, f"{i} {l}") for i, (_, l, c) in enumerate(RING, 1)], 0.76),
            ("Outer ring, network type of the city:", list(TYPE.values()), 0.24)]
    for title, items, y in rows:
        fig.text(0.002, y, title, ha="left", va="center", fontsize=7.5, fontweight="bold")
        h = [Patch(fc=c, ec="#7A8794", lw=0.4, label=v) for c, v in items]
        fig.legend(handles=h, loc="center left", bbox_to_anchor=(0.225, y), ncol=len(h), fontsize=7.5, frameon=False, columnspacing=1.0,
                   handlelength=1.1, handletextpad=0.4, borderpad=0, borderaxespad=0)
    save(fig, n)


def main():
    os.makedirs(FIG, exist_ok=True)
    d = pd.read_excel(os.path.join(OUT, "analysis_results.xlsx"), sheet_name="data")
    print("Figures 1 to 5")
    figure_1(d)
    figure_2()
    figure_3(d)
    figure_4(d)
    figure_5()
    for n, (country, city) in MAPS.items():
        print("Appendix A:", city)
        city_map(d, n, country, city)
    print("Appendix B")
    lim = {m: (d[m].min(), d[m].max()) for m, _, _ in RING}
    for n, country in CHARTS.items():
        radial_chart(d, n, country, lim)
    for n in LEGENDS:
        legend_strip(n)
    print("Saved in", FIG)


if __name__ == "__main__":
    main()
