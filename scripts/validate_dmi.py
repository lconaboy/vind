"""Validate the wind model with DMI weather stations near Copenhagen.

For each station, the script compares the measured wind (10-minute means at
the anemometer height, DMI open data) with:

- **vind**: the reference wind of Open-Meteo at 80 m, multiplied by the
  speed factor K of ``vind.urban_wind`` at the station, with the anemometer
  height as the "rider height". This tests the chain of the urban wind
  model above open terrain, sea and suburbs (not in streets).
- **Open-Meteo**: the interpolated Open-Meteo 10 m wind of ``vind.wind``,
  changed to the anemometer height with its power law. This is the
  baseline.

All series are averaged to hourly means. The Open-Meteo "past" values are
model values (forecasts), not observations.

Usage:
    uv run python scripts/validate_dmi.py [--days 30] [-o validation.png]
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone

import matplotlib.pyplot as plt
import numpy as np
import osmnx as ox
import requests
import shapely

from vind.buildings import download_surface, empty_surface
from vind.dmi import dmi_observations, hourly_mean_direction, hourly_means
from vind.elevation import open_meteo_elevation
from vind.urban_wind import UrbanWindParameters, transfer_function
from vind.wind import open_meteo_reference_wind, open_meteo_wind

STEPS_PER_DAY = 96


@dataclass(frozen=True)
class Station:
    station_id: str
    name: str
    lat: float
    lon: float
    anemometer_height: float
    """[m] above the ground."""
    surroundings: str
    standard_z0: float
    """Typical ``z0`` [m] of the surroundings (Wieringa 1993 classes), used
    if the OSM data cannot be downloaded."""


# From the DMI station API (2026-12-09): active stations with wind in the
# Copenhagen area.
STATIONS = [
    Station("06180", "Copenhagen Airport (Kastrup)", 55.6140, 12.6454, 10.0,
            "airport: grass and runways; sea to the east and south", 0.03),
    Station("06181", "Jægersborg", 55.7664, 12.5263, 10.0,
            "suburbs, parks and forest north of Copenhagen", 0.5),
    Station("06183", "Drogden Fyr", 55.5364, 12.7114, 22.44,
            "lighthouse in the sea (Øresund)", 0.0002),
]


@dataclass
class Result:
    station: Station
    time: np.ndarray
    observed: np.ndarray
    observed_direction: np.ndarray
    vind: np.ndarray
    open_meteo: np.ndarray
    k_range: tuple[float, float]
    z0_land_range: tuple[float, float]
    n_buildings: int
    surface_source: str
    """``OSM`` or ``standard z0`` (OSM could not be downloaded)."""


def metrics(model: np.ndarray, observed: np.ndarray) -> dict[str, float]:
    ok = np.isfinite(model) & np.isfinite(observed)
    m, o = model[ok], observed[ok]
    return {
        "n": int(ok.sum()),
        "mean_obs": float(o.mean()),
        "mean_model": float(m.mean()),
        "bias": float((m - o).mean()),
        "ratio": float(m.mean() / o.mean()),
        "rmse": float(np.sqrt(((m - o) ** 2).mean())),
        "r": float(np.corrcoef(m, o)[0, 1]),
    }


def evaluate(station: Station, days: int) -> Result:
    end = datetime.now(timezone.utc).replace(minute=0, second=0, microsecond=0)
    start = end - timedelta(days=days)
    t_speed, speed = dmi_observations(station.station_id, "wind_speed", start, end)
    t_dir, direction = dmi_observations(station.station_id, "wind_dir", start, end)
    obs_t, obs = hourly_means(t_speed, speed)
    dir_t, obs_dir = hourly_mean_direction(t_dir, direction)

    point, crs = ox.projection.project_geometry(shapely.Point(station.lon, station.lat))
    polygon, _ = ox.projection.project_geometry(point.buffer(600.0), crs=crs, to_latlong=True)
    try:
        surface = download_surface(polygon)
        params = UrbanWindParameters(rider_height=station.anemometer_height)
        source = "OSM"
    except requests.RequestException as error:
        print(f"  OSM download failed ({type(error).__name__}); using z0 = "
              f"{station.standard_z0} m with no buildings", flush=True)
        surface = empty_surface(crs)
        params = UrbanWindParameters(rider_height=station.anemometer_height,
                                     background_z0=station.standard_z0)
        source = "standard z0"
    table = transfer_function(surface, [station.lat], [station.lon], [0.0], params)

    steps = days * STEPS_PER_DAY
    ref = open_meteo_reference_wind(station.lat, station.lon,
                                    past_minutely_15=steps, forecast_minutely_15=1)
    elevation = float(open_meteo_elevation([station.lat], [station.lon])[0])
    om = open_meteo_wind(station.lat, station.lon, elevation, height=station.anemometer_height,
                         past_minutely_15=steps, forecast_minutely_15=1)
    k, _ = table.at(ref.direction)
    vind_t, vind = hourly_means(ref.time, k[0] * ref.speed)
    om_t, om_speed = hourly_means(om.time, om.speed)

    common = np.intersect1d(np.intersect1d(obs_t, vind_t), np.intersect1d(om_t, dir_t))
    pick = lambda t, v: v[np.searchsorted(t, common)]  # noqa: E731
    return Result(
        station=station,
        time=common,
        observed=pick(obs_t, obs),
        observed_direction=pick(dir_t, obs_dir),
        vind=pick(vind_t, vind),
        open_meteo=pick(om_t, om_speed),
        k_range=(float(table.speed_factor.min()), float(table.speed_factor.max())),
        z0_land_range=(float(np.nanmin(table.z0)), float(np.nanmax(table.z0))),
        n_buildings=len(surface.buildings),
        surface_source=source,
    )


def by_sector(result: Result, n: int = 8) -> list[tuple[float, int, float, float]]:
    """(sector centre, hours, ratio vind, ratio Open-Meteo) for each direction sector."""
    width = 360 / n
    sector = np.floor(((result.observed_direction + width / 2) % 360) / width).astype(int)
    rows = []
    for i in range(n):
        sel = sector == i
        if sel.sum() < 5:
            continue
        o = result.observed[sel].mean()
        rows.append((i * width, int(sel.sum()), result.vind[sel].mean() / o,
                     result.open_meteo[sel].mean() / o))
    return rows


def report(results: list[Result]) -> None:
    print("\n| Station | Hours | Mean obs [m/s] | Model | Mean [m/s] | Ratio | Bias [m/s] | RMSE [m/s] | r |")
    print("|---|---|---|---|---|---|---|---|---|")
    for res in results:
        for label, model in (("vind", res.vind), ("Open-Meteo", res.open_meteo)):
            m = metrics(model, res.observed)
            print(f"| {res.station.name} | {m['n']} | {m['mean_obs']:.2f} | {label} | "
                  f"{m['mean_model']:.2f} | {m['ratio']:.2f} | {m['bias']:+.2f} | "
                  f"{m['rmse']:.2f} | {m['r']:.2f} |")
    for res in results:
        print(f"\n{res.station.name} (surface: {res.surface_source}): "
              f"{res.n_buildings} buildings in 600 m, "
              f"K = {res.k_range[0]:.2f} to {res.k_range[1]:.2f}, "
              f"z0 = {res.z0_land_range[0]:.3f} to {res.z0_land_range[1]:.3f} m")
        print("  sector  hours  ratio vind  ratio Open-Meteo")
        for centre, hours, rv, ro in by_sector(res):
            print(f"  {centre:5.0f}  {hours:5d}  {rv:9.2f}  {ro:9.2f}")


def plot(results: list[Result], path: str | None) -> None:
    fig, axes = plt.subplots(2, len(results), figsize=(5 * len(results), 9), layout="constrained")
    for col, res in enumerate(results):
        ax = axes[0, col]
        top = max(np.nanmax(res.observed), np.nanmax(res.vind), np.nanmax(res.open_meteo)) * 1.05
        ax.scatter(res.observed, res.open_meteo, s=4, alpha=0.4, label="Open-Meteo", color="tab:blue")
        ax.scatter(res.observed, res.vind, s=4, alpha=0.4, label="vind", color="tab:green")
        ax.plot([0, top], [0, top], color="k", linewidth=0.8)
        ax.set_xlim(0, top)
        ax.set_ylim(0, top)
        ax.set_aspect("equal")
        ax.set_xlabel("Observed [m/s]")
        ax.set_ylabel("Model [m/s]")
        ax.set_title(f"{res.station.name}\n{res.station.anemometer_height:g} m, hourly means")
        ax.legend(loc="upper left", markerscale=3)
        ax = axes[1, col]
        rows = by_sector(res)
        centres = [r[0] for r in rows]
        ax.plot(centres, [r[2] for r in rows], "o-", color="tab:green", label="vind")
        ax.plot(centres, [r[3] for r in rows], "s-", color="tab:blue", label="Open-Meteo")
        ax.axhline(1.0, color="k", linewidth=0.8)
        ax.set_xticks(range(0, 360, 45))
        ax.set_xlabel("Observed wind direction (from) [deg]")
        ax.set_ylabel("Mean model / mean observed")
        ax.set_ylim(0, 2)
        ax.grid(alpha=0.3)
        ax.legend()
    days = (results[0].time[-1] - results[0].time[0]).astype(int) / 86400
    fig.suptitle(f"Wind model against DMI stations, {days:.0f} days to "
                 f"{str(results[0].time[-1])[:13]} UTC")
    if path:
        fig.savefig(path, dpi=130)
        print(f"\nWrote {path}")
    else:
        plt.show()


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--days", type=int, default=30)
    parser.add_argument("-o", "--output", help="image file (default: show a window)")
    args = parser.parse_args(argv)
    results = []
    for station in STATIONS:
        print(f"{station.name} ...", flush=True)
        results.append(evaluate(station, args.days))
    report(results)
    plot(results, args.output)


if __name__ == "__main__":
    main()
