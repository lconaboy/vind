"""Plot the urban wind model (method B) at a point.

The script:

1. downloads the buildings and land cover around the point from OSM,
2. finds the direction of the nearest street,
3. calculates the transfer function (K, D) for each wind direction,
4. gets the reference wind (80 m) and the 10 m wind from Open-Meteo,
5. plots K and D, a map of the buildings, and the wind at the cyclist.

Usage:
    uv run python scripts/plot_urban_wind.py [--lat 55.6615555] [--lon 12.6075816]
        [--street-bearing DEG] [--past-hours 24] [--future-hours 48] [-o urban_wind.png]
"""

from __future__ import annotations

import argparse
from collections import Counter
from collections.abc import Sequence
from datetime import datetime, timezone
from zoneinfo import ZoneInfo

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import osmnx as ox
import shapely
from matplotlib.collections import PatchCollection
from matplotlib.patches import Polygon as MplPolygon
from pyproj import Transformer

from vind.buildings import UrbanSurface, download_surface
from vind.elevation import open_meteo_elevation
from vind.network import BIKE_FILTERS, use_default_cache
from vind.urban_wind import TransferTable, path_bearings, rider_wind, transfer_function
from vind.wind import open_meteo_reference_wind, open_meteo_wind

STEPS_PER_HOUR = 4
MAP_RADIUS = 250.0  # m


def nearest_street_bearing(lat: float, lon: float) -> float:
    """Direction [degrees from north] of the nearest street a cyclist can use."""
    use_default_cache()
    G = ox.graph_from_point((lat, lon), dist=200, custom_filter=BIKE_FILTERS, simplify=True)
    Gp = ox.project_graph(G)
    to_xy = Transformer.from_crs("EPSG:4326", Gp.graph["crs"], always_xy=True)
    x, y = to_xy.transform(lon, lat)
    u, v, k = ox.distance.nearest_edges(Gp, x, y)
    data = Gp.edges[u, v, k]
    if "geometry" in data:
        line = data["geometry"]
    else:
        line = shapely.LineString([(Gp.nodes[n]["x"], Gp.nodes[n]["y"]) for n in (u, v)])
    s = line.project(shapely.Point(x, y))
    pts = [line.interpolate(min(max(s + ds, 0), line.length)) for ds in (-5.0, 0.0, 5.0)]
    back = Transformer.from_crs(Gp.graph["crs"], "EPSG:4326", always_xy=True)
    lons, lats = back.transform([p.x for p in pts], [p.y for p in pts])
    return float(path_bearings(lats, lons)[1])


def plot_map(ax, surface: UrbanSurface, lat: float, lon: float, table: TransferTable) -> None:
    to_xy = Transformer.from_crs("EPSG:4326", surface.crs, always_xy=True)
    x0, y0 = to_xy.transform(lon, lat)
    area = shapely.Point(x0, y0).buffer(MAP_RADIUS)
    idx = surface.building_tree.query(area, predicate="intersects")
    patches, values = [], []
    for i in idx:
        geom = surface.buildings[i]
        for poly in getattr(geom, "geoms", [geom]):
            if poly.geom_type != "Polygon":
                continue
            xy = np.asarray(poly.exterior.coords) - [x0, y0]
            patches.append(MplPolygon(xy, closed=True))
            values.append(surface.heights[i])
    for j in surface.land_tree.query(area, predicate="intersects"):
        geom = surface.land_cover[j]
        for poly in getattr(geom, "geoms", [geom]):
            if poly.geom_type == "Polygon":
                xy = np.asarray(poly.exterior.coords) - [x0, y0]
                color = "lightblue" if surface.land_z0[j] < 0.01 else "palegreen"
                ax.add_patch(MplPolygon(xy, closed=True, color=color, zorder=0))
    coll = PatchCollection(patches, cmap="viridis", edgecolor="k", linewidth=0.2)
    coll.set_array(np.array(values))
    ax.add_collection(coll)
    plt.colorbar(coll, ax=ax, label="Building height [m]")
    b = np.radians(table.street_bearing[0])
    ax.plot([-60 * np.sin(b), 60 * np.sin(b)], [-60 * np.cos(b), 60 * np.cos(b)],
            color="tab:red", linewidth=2, label="street")
    ax.plot(0, 0, "r*", markersize=12)
    ax.set_xlim(-MAP_RADIUS, MAP_RADIUS)
    ax.set_ylim(-MAP_RADIUS, MAP_RADIUS)
    ax.set_aspect("equal")
    ax.set_xlabel("East [m]")
    ax.set_ylabel("North [m]")
    ax.set_title("Buildings (OSM; colour = height)")
    ax.legend(loc="lower right", fontsize=8)


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lat", type=float, default=55.6615555)
    parser.add_argument("--lon", type=float, default=12.6075816)
    parser.add_argument("--street-bearing", type=float,
                        help="direction of the street [deg] (default: nearest OSM street)")
    parser.add_argument("--past-hours", type=float, default=24.0)
    parser.add_argument("--future-hours", type=float, default=48.0)
    parser.add_argument("-o", "--output", help="image file (default: show a window)")
    args = parser.parse_args(argv)

    # Buildings and land cover in a circle that contains all the upwind wedges.
    to_xy = ox.projection.project_geometry(shapely.Point(args.lon, args.lat))
    circle, crs = to_xy[0].buffer(600.0), to_xy[1]
    polygon, _ = ox.projection.project_geometry(circle, crs=crs, to_latlong=True)
    print("Downloading buildings and land cover ...")
    surface = download_surface(polygon)
    sources = Counter(surface.height_source)
    print(f"Buildings: {len(surface.buildings)} (height from: {dict(sources)})")
    print(f"Land-cover polygons: {len(surface.land_cover)}")

    bearing = args.street_bearing
    if bearing is None:
        bearing = nearest_street_bearing(args.lat, args.lon)
    print(f"Street bearing: {bearing:.0f} deg")

    table = transfer_function(surface, [args.lat], [args.lon], [bearing])
    if table.in_canyon[0]:
        print(f"Street canyon: H = {table.canyon_height[0]:.1f} m, "
              f"W = {table.canyon_width[0]:.1f} m, H/W = {table.aspect_ratio[0]:.2f}")
    else:
        print("Not in a street canyon")
    print(f"K: min {table.speed_factor.min():.2f}, max {table.speed_factor.max():.2f}")

    past = round(args.past_hours * STEPS_PER_HOUR)
    future = round(args.future_hours * STEPS_PER_HOUR)
    ref = open_meteo_reference_wind(args.lat, args.lon, past_minutely_15=past,
                                    forecast_minutely_15=future)
    elevation = float(open_meteo_elevation([args.lat], [args.lon])[0])
    w10 = open_meteo_wind(args.lat, args.lon, elevation, past_minutely_15=past,
                          forecast_minutely_15=future)
    speed, direction = rider_wind(table, ref.speed, ref.direction)

    tz = ZoneInfo(ref.timezone)
    times = [datetime.fromtimestamp(t, timezone.utc).astimezone(tz)
             for t in ref.time.astype("int64")]
    now = datetime.now(timezone.utc).astimezone(tz)

    fig = plt.figure(figsize=(13, 11), layout="constrained")
    axes = fig.subplot_mosaic([["k", "map"], ["speed", "speed"], ["dir", "dir"]],
                              height_ratios=[1.3, 1, 0.7])
    ax = axes["k"]
    ax.plot(table.sectors, table.speed_factor[0], "o-", color="tab:blue", label="K")
    ax.set_xlabel("Reference wind direction (from) [deg]")
    ax.set_ylabel("K = u_rider / u_80m", color="tab:blue")
    ax.set_xticks(range(0, 361, 45))
    ax.set_ylim(bottom=0)
    ax.grid(alpha=0.3)
    ax2 = ax.twinx()
    ax2.plot(table.sectors, table.direction_change[0], "s--", color="tab:red",
             markersize=3, label="D")
    ax2.set_ylabel("D (direction change) [deg]", color="tab:red")
    ax2.set_ylim(-90, 90)
    ax.set_title("Transfer function at the point")
    plot_map(axes["map"], surface, args.lat, args.lon, table)

    ax = axes["speed"]
    ax.plot(times, ref.speed, label="Reference (80 m)", color="0.5")
    ax.plot(times, w10.speed, label="Open-Meteo 10 m (interpolated)", color="tab:blue")
    ax.plot(times, speed[0], label=f"At the cyclist ({table.params.rider_height:g} m), method B",
            color="tab:green", linewidth=2)
    ax.set_ylabel("Wind speed [m/s]")
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper left", fontsize=9)
    ax = axes["dir"]
    ax.scatter(times, ref.direction, s=4, color="0.5", label="Reference (80 m)")
    ax.scatter(times, direction[0], s=4, color="tab:green", label="At the cyclist")
    ax.set_ylim(0, 360)
    ax.set_yticks([0, 90, 180, 270, 360], ["N", "E", "S", "W", "N"])
    ax.set_ylabel("Direction (from)")
    ax.legend(loc="upper left", fontsize=9, markerscale=3)
    for name in ("speed", "dir"):
        axes[name].axvspan(times[0], now, color="0.92", zorder=0)
        axes[name].axvline(now, color="0.3", linestyle="--", linewidth=1)
        axes[name].grid(alpha=0.3)
        axes[name].xaxis.set_major_formatter(mdates.DateFormatter("%a %H:%M", tz=tz))
    axes["dir"].set_xlabel(f"Time ({ref.timezone})")
    canyon = (f"street canyon H/W = {table.aspect_ratio[0]:.2f}" if table.in_canyon[0]
              else "not in a street canyon")
    fig.suptitle(f"Urban wind (method B) at {args.lat:.5f}, {args.lon:.5f}: "
                 f"street {bearing:.0f} deg, {canyon}")
    if args.output:
        fig.savefig(args.output, dpi=130)
        print(f"Wrote {args.output}")
    else:
        plt.show()


if __name__ == "__main__":
    main()
