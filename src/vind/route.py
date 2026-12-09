"""Elevation profile of a matched route, and the time to ride it."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from os import PathLike

import numpy as np
import shapely
from pyproj import Transformer
from scipy.ndimage import gaussian_filter1d

from vind.elevation import ElevationFunction, open_meteo_elevation
from vind.gpx import RoutePoints, read_gpx
from vind.matching import MatchedRoute, MatchingOptions, match_route
from vind.network import download_network, tag_values
from vind.power import AIR_DENSITY, CyclistParameters, SimulationResult, simulate


@dataclass(frozen=True)
class RouteProfile:
    """A route sampled at regular distance intervals."""

    distance: np.ndarray
    """Distance from the start [m]."""
    lat: np.ndarray
    """Latitude [degrees]."""
    lon: np.ndarray
    """Longitude [degrees]."""
    elevation: np.ndarray
    """Smoothed road elevation [m]."""
    gradient: np.ndarray
    """Road gradient dh/dx [-] from the smoothed elevation."""
    on_structure: np.ndarray
    """True on bridges and in tunnels, where elevation is interpolated."""

    @property
    def length(self) -> float:
        """Length of the route [m]."""
        return float(self.distance[-1])

    @property
    def elevation_gain(self) -> float:
        """Total climb [m]."""
        return float(np.clip(np.diff(self.elevation), 0, None).sum())

    @property
    def elevation_loss(self) -> float:
        """Total descent [m], as a positive number."""
        return float(-np.clip(np.diff(self.elevation), None, 0).sum())


def _is_structure(edge: dict) -> bool:
    bridge = tag_values(edge.get("bridge")) - {"no"}
    tunnel = tag_values(edge.get("tunnel")) - {"no", "building_passage"}
    return bool(bridge or tunnel)


def build_profile(
    route: MatchedRoute,
    *,
    spacing: float = 25.0,
    smoothing: float = 50.0,
    elevation: ElevationFunction = open_meteo_elevation,
) -> RouteProfile:
    """Sample a matched route and find its elevation and gradient.

    Parameters
    ----------
    route:
        Route from :func:`vind.matching.match_route`.
    spacing:
        Maximum distance between samples [m].
    smoothing:
        Standard deviation of the Gaussian filter applied to elevation [m].
        The terrain model has a 90 m resolution, so its raw gradient is
        noisy at short scales.
    elevation:
        Source of terrain elevation, ``f(lat, lon) -> metres``.

    On bridges and in tunnels the road is not at ground level. There, the
    elevation is interpolated linearly between the ends of the structure.
    """
    line = route.geometry()
    length = line.length
    n = max(1, int(np.ceil(length / spacing)))
    distance = np.linspace(0.0, length, n + 1)

    points = shapely.line_interpolate_point(line, distance)
    to_latlon = Transformer.from_crs(route.graph.graph["crs"], "EPSG:4326", always_xy=True)
    lon, lat = to_latlon.transform(shapely.get_x(points), shapely.get_y(points))
    lon, lat = np.asarray(lon), np.asarray(lat)

    # Mark samples that are on a bridge or in a tunnel.
    ends = np.cumsum([t.length for t in route.traversals])
    structure = np.array([_is_structure(route.edge_data(t)) for t in route.traversals])
    which = np.minimum(np.searchsorted(ends, distance, side="left"), len(ends) - 1)
    on_structure = structure[which]

    ground = ~on_structure
    if not ground.any():
        ground[:] = True
    terrain = np.full(len(distance), np.nan)
    terrain[ground] = elevation(lat[ground], lon[ground])
    terrain = np.interp(distance, distance[ground], terrain[ground])

    step = distance[1] - distance[0]
    smoothed = gaussian_filter1d(terrain, sigma=smoothing / step, mode="nearest")
    gradient = np.gradient(smoothed, distance)
    return RouteProfile(
        distance=distance,
        lat=lat,
        lon=lon,
        elevation=smoothed,
        gradient=gradient,
        on_structure=on_structure,
    )


def profile_from_points(
    points: RoutePoints,
    *,
    buffer: float = 500.0,
    matching: MatchingOptions | None = None,
    spacing: float = 25.0,
    smoothing: float = 50.0,
    elevation: ElevationFunction = open_meteo_elevation,
) -> RouteProfile:
    """Download the network, match the points to it, and build the profile."""
    G = download_network(points, buffer=buffer)
    route = match_route(G, points, matching)
    return build_profile(route, spacing=spacing, smoothing=smoothing, elevation=elevation)


def profile_from_gpx(path: str | PathLike[str], **kwargs) -> RouteProfile:
    """:func:`profile_from_points` for the points of a GPX file."""
    return profile_from_points(read_gpx(path), **kwargs)


@dataclass(frozen=True)
class TravelTime:
    """Result of :func:`travel_time`."""

    time: float
    """Time to ride the route [s]."""
    distance: float
    """Length of the route [m]."""
    simulation: SimulationResult
    """Speed and distance as functions of time."""

    @property
    def average_speed(self) -> float:
        """Average speed [m/s]."""
        return self.distance / self.time


def travel_time(
    profile: RouteProfile,
    params: CyclistParameters,
    power: float,
    *,
    headwind: float | Callable[[float, float], float] = 0.0,
    air_density: float = AIR_DENSITY,
    initial_speed: float = 1.0,
    max_speed: float | None = None,
    max_step: float = 5.0,
) -> TravelTime:
    """Time to ride a route at constant pedal power.

    Solves the Dahmen et al. (2011) model along the route; see
    :func:`vind.power.simulate`. ``max_speed`` [m/s] makes the rider brake
    instead of going faster, e.g. on descents. ``headwind`` [m/s] is a
    constant or a function ``headwind(t, x)`` of the time from the start [s]
    and the distance [m], for example
    :meth:`vind.route_wind.RouteWind.headwind`.
    """
    d, g = profile.distance, profile.gradient

    def gradient(x: float) -> float:
        return float(np.interp(x, d, g))

    sim = simulate(
        params,
        power,
        gradient=gradient,
        headwind=headwind,
        air_density=air_density,
        initial_speed=initial_speed,
        distance_end=profile.length,
        max_speed=max_speed,
        max_step=max_step,
    )
    if sim.finish_time is None:
        raise RuntimeError("the rider did not reach the end of the route")
    return TravelTime(time=sim.finish_time, distance=profile.length, simulation=sim)
