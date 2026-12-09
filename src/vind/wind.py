"""Wind from the Open-Meteo forecast API, interpolated to a point.

Open-Meteo serves wind speed, wind direction and wind gusts in 15-minute
steps (``minutely_15``). See https://open-meteo.com/en/docs. Speed and
direction are given at 10 m and 80 m above the ground. Gusts are given at
10 m only. In Central Europe and North America some models give native
15-minute data. In other regions, Open-Meteo interpolates hourly data in
time.

Open-Meteo does not interpolate in space. It gives the values of one grid
cell of the weather model, and that cell can be some kilometres from the
requested point. Its ``elevation`` parameter changes the temperature, but
it does not change the wind. Thus this module does the interpolation:

1. **Latitude and longitude.** The module requests a ring of points around
   the target, with ``cell_selection=nearest``. Each point gives one grid
   cell. The module makes a Delaunay triangulation of the cell centres and
   interpolates linearly in the triangle that contains the target. If no
   triangle contains the target (for example, a coarse model gives only one
   cell), the module uses the nearest cell.
2. **Elevation.** Each grid cell has a ground height (the mean height of the
   terrain in the cell). The target is at ``elevation + height``, where
   ``elevation`` is the terrain elevation at the target (for example, from
   :mod:`vind.elevation`) and ``height`` is the height above the ground. For
   each cell, the module calculates the wind at the same altitude above sea
   level. On a hill above the mean terrain of the cell, the wind thus comes
   from higher in the wind profile of the cell. The wind profile is a power
   law, ``u(h) = u_10 (h / 10 m)^alpha``. The exponent ``alpha`` comes from
   the speeds at 10 m and 80 m. Gusts use the same factor as the speed. The
   direction changes linearly in ``ln(h)`` between 10 m and 80 m.

Speeds are scalars and are interpolated as scalars. Directions are
interpolated as vectors weighted by the speed, so 350 degrees and 10 degrees
give 0 degrees.
"""

from __future__ import annotations

from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np
import requests
from scipy.spatial import Delaunay, QhullError

from vind.elevation import get_json

OPEN_METEO_FORECAST_URL = "https://api.open-meteo.com/v1/forecast"
MAX_LOCATIONS_PER_REQUEST = 100
EARTH_RADIUS = 6_371_000.0  # m

STENCIL_RADII = (1_000.0, 3_000.0, 9_000.0)
"""Radii [m] of the rings of points that find the grid cells near the target.

The rings find the neighbouring cells of models with grid spacings from
about 1 km (regional models) to about 10 km (global models).
"""
STENCIL_DIRECTIONS = 8

REFERENCE_HEIGHT = 10.0  # m
UPPER_HEIGHT = 80.0  # m
MIN_HEIGHT = 1.0  # m
MAX_HEIGHT = 200.0  # m
DEFAULT_SHEAR_EXPONENT = 1 / 7
MAX_SHEAR_EXPONENT = 0.6

VARIABLES = (
    "wind_speed_10m",
    "wind_direction_10m",
    "wind_speed_80m",
    "wind_direction_80m",
    "wind_gusts_10m",
)


@dataclass(frozen=True)
class WindCell:
    """Wind time series of one grid cell of the weather model."""

    lat: float
    """Latitude of the cell centre [degrees]."""
    lon: float
    """Longitude of the cell centre [degrees]."""
    elevation: float
    """Mean ground height of the cell [m]."""
    speed_10m: np.ndarray
    """Wind speed at 10 m [m/s]."""
    direction_10m: np.ndarray
    """Wind direction at 10 m [degrees, the direction the wind comes from]."""
    speed_80m: np.ndarray
    """Wind speed at 80 m [m/s]."""
    direction_80m: np.ndarray
    """Wind direction at 80 m [degrees]."""
    gusts_10m: np.ndarray
    """Wind gusts at 10 m [m/s]."""


@dataclass(frozen=True)
class WindSeries:
    """Wind time series at one point."""

    time: np.ndarray
    """Start of each 15-minute step (``datetime64[s]``, UTC)."""
    speed: np.ndarray
    """Wind speed [m/s]."""
    direction: np.ndarray
    """Wind direction [degrees clockwise from north, the direction the wind
    comes from]."""
    gusts: np.ndarray
    """Wind gusts [m/s]."""
    lat: float
    lon: float
    elevation: float | None
    """Terrain elevation at the point [m], or None if not used."""
    height: float
    """Height above the ground [m]."""
    timezone: str
    """Time zone at the point (tz database name), for display."""


def open_meteo_wind(
    lat: float,
    lon: float,
    elevation: float | None = None,
    *,
    height: float = REFERENCE_HEIGHT,
    past_minutely_15: int = 96,
    forecast_minutely_15: int = 192,
    session: requests.Session | None = None,
    url: str = OPEN_METEO_FORECAST_URL,
    timeout: float = 30.0,
    retries: int = 3,
) -> WindSeries:
    """Wind at a point, in 15-minute steps, from Open-Meteo.

    Args:
        lat, lon: Position [degrees].
        elevation: Terrain elevation at the point [m]. If None, the height
            is measured from the ground of each grid cell, and the elevation
            has no effect.
        height: Height above the ground [m].
        past_minutely_15: Number of 15-minute steps before the current step.
        forecast_minutely_15: Number of 15-minute steps from the current step
            (the current step is the first one).

    The function sends ``1 + 8 * 3 = 25`` locations to Open-Meteo. The free
    API counts each location as one call.
    """
    time, tz, used = _nearby_cells(
        lat, lon, past_minutely_15, forecast_minutely_15, session, url, timeout, retries
    )
    speeds, directions, gusts = [], [], []
    for _, cell in used:
        h = height if elevation is None else elevation + height - cell.elevation
        s, d, g = wind_at_height(cell, h)
        speeds.append(s)
        directions.append(d)
        gusts.append(g)
    w = np.array([w for w, _ in used])[:, None]
    speeds = np.array(speeds)
    return WindSeries(
        time=time,
        speed=np.sum(w * speeds, axis=0),
        direction=blend_directions(np.array(directions), w * speeds),
        gusts=np.sum(w * np.array(gusts), axis=0),
        lat=float(lat),
        lon=float(lon),
        elevation=None if elevation is None else float(elevation),
        height=float(height),
        timezone=tz,
    )


def open_meteo_reference_wind(
    lat: float,
    lon: float,
    *,
    past_minutely_15: int = 96,
    forecast_minutely_15: int = 192,
    session: requests.Session | None = None,
    url: str = OPEN_METEO_FORECAST_URL,
    timeout: float = 30.0,
    retries: int = 3,
) -> WindSeries:
    """Wind at 80 m above the ground, for the urban wind model.

    The 80 m speed and direction are interpolated horizontally, as in
    :func:`open_meteo_wind`, with no change for height or elevation. At 80 m
    the wind is above the buildings of most cities (``doc/urban_wind.md``,
    section 4). Open-Meteo has no gusts at 80 m: ``gusts`` are the gusts at
    10 m.
    """
    time, tz, used = _nearby_cells(
        lat, lon, past_minutely_15, forecast_minutely_15, session, url, timeout, retries
    )
    w = np.array([w for w, _ in used])[:, None]
    speeds = np.array([c.speed_80m for _, c in used])
    return WindSeries(
        time=time,
        speed=np.sum(w * speeds, axis=0),
        direction=blend_directions(np.array([c.direction_80m for _, c in used]), w * speeds),
        gusts=np.sum(w * np.array([c.gusts_10m for _, c in used]), axis=0),
        lat=float(lat),
        lon=float(lon),
        elevation=None,
        height=UPPER_HEIGHT,
        timezone=tz,
    )


def _nearby_cells(
    lat: float,
    lon: float,
    past_minutely_15: int,
    forecast_minutely_15: int,
    session: requests.Session | None,
    url: str,
    timeout: float,
    retries: int,
) -> tuple[np.ndarray, str, list[tuple[float, WindCell]]]:
    """Times, time zone, and the (weight, cell) pairs for interpolation."""
    stencil_lat, stencil_lon = _stencil(lat, lon)
    time, tz, cells = fetch_wind_cells(
        stencil_lat,
        stencil_lon,
        past_minutely_15=past_minutely_15,
        forecast_minutely_15=forecast_minutely_15,
        session=session,
        url=url,
        timeout=timeout,
        retries=retries,
    )
    cells = _unique_cells(cells)
    weights = interpolation_weights(
        lat, lon, np.array([c.lat for c in cells]), np.array([c.lon for c in cells])
    )
    used = [(w, c) for w, c in zip(weights, cells, strict=True) if w != 0.0]
    return time, tz, used


def fetch_wind_cells(
    lat: Sequence[float] | np.ndarray,
    lon: Sequence[float] | np.ndarray,
    *,
    past_minutely_15: int,
    forecast_minutely_15: int,
    session: requests.Session | None = None,
    url: str = OPEN_METEO_FORECAST_URL,
    timeout: float = 30.0,
    retries: int = 3,
) -> tuple[np.ndarray, str, list[WindCell]]:
    """Wind of the nearest grid cell to each point, from Open-Meteo.

    Returns the times (``datetime64[s]``, UTC), the time zone of the first
    point, and one :class:`WindCell` for each point. Two points in the same
    cell give two equal cells.
    """
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    lon = np.atleast_1d(np.asarray(lon, dtype=float))
    if lat.shape != lon.shape:
        raise ValueError("lat and lon must have the same shape")
    if past_minutely_15 < 0 or forecast_minutely_15 < 0:
        raise ValueError("the numbers of steps must not be negative")
    if past_minutely_15 + forecast_minutely_15 == 0:
        raise ValueError("request at least one step")
    http = session or requests.Session()

    time: np.ndarray | None = None
    tz = "GMT"
    cells: list[WindCell] = []
    for start in range(0, len(lat), MAX_LOCATIONS_PER_REQUEST):
        stop = start + MAX_LOCATIONS_PER_REQUEST
        n = len(lat[start:stop])
        params = {
            "latitude": ",".join(f"{v:.5f}" for v in lat[start:stop]),
            "longitude": ",".join(f"{v:.5f}" for v in lon[start:stop]),
            "minutely_15": ",".join(VARIABLES),
            "past_minutely_15": past_minutely_15,
            "forecast_minutely_15": forecast_minutely_15,
            "wind_speed_unit": "ms",
            "timeformat": "unixtime",
            "timezone": "auto",
            "cell_selection": "nearest",
            # "nan" disables downscaling: the response then gives the mean
            # ground height of the grid cell, not the height of the point.
            "elevation": ",".join(["nan"] * n),
        }
        payload = get_json(http, url, params, timeout, retries)
        locations = payload if isinstance(payload, list) else [payload]
        if len(locations) != n:
            raise RuntimeError("Open-Meteo returned the wrong number of locations")
        for loc in locations:
            data = loc["minutely_15"]
            t = np.array(data["time"], dtype="int64").astype("datetime64[s]")
            if time is None:
                time = t
                tz = loc.get("timezone", tz)
            elif not np.array_equal(time, t):
                raise RuntimeError("Open-Meteo returned different times for the points")
            cells.append(
                WindCell(
                    lat=float(loc["latitude"]),
                    lon=float(loc["longitude"]),
                    elevation=float(loc["elevation"]),
                    # None (no data) becomes NaN.
                    **{
                        name.replace("wind_", ""): np.array(data[name], dtype=float)
                        for name in VARIABLES
                    },
                )
            )
    assert time is not None
    return time, tz, cells


def interpolation_weights(
    lat: float, lon: float, cell_lat: np.ndarray, cell_lon: np.ndarray
) -> np.ndarray:
    """Weights of the cells for linear interpolation to (lat, lon).

    The weights are the barycentric coordinates of the target in the
    Delaunay triangle that contains it, so at most three weights are not
    zero. If no triangle contains the target, the nearest cell has weight 1.
    """
    x, y = _local_xy(lat, lon, np.asarray(cell_lat), np.asarray(cell_lon))
    points = np.column_stack([x, y])
    distance = np.hypot(x, y)
    weights = np.zeros(len(points))
    nearest = int(np.argmin(distance))
    if distance[nearest] < 1.0 or len(points) < 3:
        weights[nearest] = 1.0
        return weights
    try:
        tri = Delaunay(points)
    except QhullError:  # all cells on one line
        weights[nearest] = 1.0
        return weights
    simplex = int(tri.find_simplex(np.zeros((1, 2)))[0])
    if simplex < 0:
        weights[nearest] = 1.0
        return weights
    transform = tri.transform[simplex]
    b = transform[:2] @ (np.zeros(2) - transform[2])
    weights[tri.simplices[simplex]] = np.append(b, 1.0 - b.sum())
    return weights


def wind_at_height(cell: WindCell, height: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Wind speed, direction and gusts of a cell at a height above its ground.

    The height is limited to the range ``MIN_HEIGHT`` to ``MAX_HEIGHT``.
    """
    h = float(np.clip(height, MIN_HEIGHT, MAX_HEIGHT))
    alpha = shear_exponent(cell.speed_10m, cell.speed_80m)
    factor = (h / REFERENCE_HEIGHT) ** alpha
    t = np.clip(np.log(h / REFERENCE_HEIGHT) / np.log(UPPER_HEIGHT / REFERENCE_HEIGHT), 0, 1)
    direction = blend_directions(
        np.array([cell.direction_10m, cell.direction_80m]), np.array([[1.0 - t], [t]])
    )
    return cell.speed_10m * factor, direction, cell.gusts_10m * factor


def shear_exponent(speed_10m: np.ndarray, speed_80m: np.ndarray) -> np.ndarray:
    """Power-law exponent of the wind profile, from the speeds at 10 m and 80 m.

    If a speed is zero, the exponent is ``DEFAULT_SHEAR_EXPONENT``. The
    exponent is limited to the range 0 to ``MAX_SHEAR_EXPONENT``.
    """
    with np.errstate(divide="ignore", invalid="ignore"):
        alpha = np.log(speed_80m / speed_10m) / np.log(UPPER_HEIGHT / REFERENCE_HEIGHT)
    alpha = np.where(np.isfinite(alpha), alpha, DEFAULT_SHEAR_EXPONENT)
    # Keep NaN where there is no data.
    alpha = np.where(np.isnan(speed_10m) | np.isnan(speed_80m), np.nan, alpha)
    return np.clip(alpha, 0.0, MAX_SHEAR_EXPONENT)


def blend_directions(directions: np.ndarray, weights: np.ndarray) -> np.ndarray:
    """Weighted mean of directions [degrees] as unit vectors.

    ``directions`` has shape (n, time). ``weights`` has shape (n, time) or
    (n, 1). If the weighted vectors cancel, the result is 0 degrees.
    """
    rad = np.radians(directions)
    east = np.sum(weights * np.sin(rad), axis=0)
    north = np.sum(weights * np.cos(rad), axis=0)
    # Adding 360 first makes tiny negative angles round to 0, not 360.
    return (np.degrees(np.arctan2(east, north)) + 360.0) % 360.0


def _stencil(lat: float, lon: float) -> tuple[np.ndarray, np.ndarray]:
    """The target and rings of points around it."""
    angles = 2 * np.pi * np.arange(STENCIL_DIRECTIONS) / STENCIL_DIRECTIONS
    north = np.concatenate([[0.0]] + [r * np.cos(angles) for r in STENCIL_RADII])
    east = np.concatenate([[0.0]] + [r * np.sin(angles) for r in STENCIL_RADII])
    dlat = np.degrees(north / EARTH_RADIUS)
    dlon = np.degrees(east / (EARTH_RADIUS * np.cos(np.radians(lat))))
    return lat + dlat, lon + dlon


def _local_xy(
    lat0: float, lon0: float, lat: np.ndarray, lon: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """East and north distances [m] from (lat0, lon0) (equirectangular)."""
    x = EARTH_RADIUS * np.radians(lon - lon0) * np.cos(np.radians(lat0))
    y = EARTH_RADIUS * np.radians(lat - lat0)
    return x, y


def _unique_cells(cells: list[WindCell]) -> list[WindCell]:
    seen: dict[tuple[float, float], WindCell] = {}
    for c in cells:
        seen.setdefault((round(c.lat, 5), round(c.lon, 5)), c)
    return list(seen.values())
