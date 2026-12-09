"""Headwind along a route, as a function of distance and time.

This module connects the wind model to the travel time (phase 2 of
``doc/urban_wind.md``):

1. Calculate the transfer function ``K``, ``D`` (:mod:`vind.urban_wind`) at
   each point of the route profile. The direction of travel is used as the
   direction of the street.
2. Get the reference wind at 80 m from Open-Meteo for the time of the ride
   (:func:`vind.wind.open_meteo_reference_wind`), at the middle point of the
   route.
3. Calculate the headwind at each point and each 15-minute step::

       w = K u_ref cos(theta_ref + D - theta_travel)

   and smooth it along the route (the wind on the cyclist cannot change
   suddenly, for example at the end of a street canyon).
4. :meth:`RouteWind.headwind` interpolates ``w`` in distance and time. It
   has the signature ``headwind(t, x)`` of :func:`vind.power.simulate`, with
   ``t`` in seconds from the start of the ride.

Limits: one reference wind for the full route (correct for routes of some
kilometres; Open-Meteo cells are approximately 1 km); the direction of
travel is the direction of the street, so the canyon model uses the axis
of the road that the cyclist rides on.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone

import numpy as np
from scipy.ndimage import gaussian_filter1d

from vind.buildings import UrbanSurface, download_surface
from vind.gpx import RoutePoints
from vind.network import route_polygon
from vind.urban_wind import (
    TransferTable,
    UrbanWindParameters,
    path_bearings,
    rider_wind,
    transfer_function,
)
from vind.wind import WindSeries, open_meteo_reference_wind

STEP_SECONDS = 900  # 15 minutes


@dataclass(frozen=True)
class RouteWind:
    """Wind along a route, at each profile point and each time step."""

    distance: np.ndarray
    """Distance of the profile points from the start [m], shape (points,)."""
    bearing: np.ndarray
    """Direction of travel at each point [degrees from north]."""
    start: np.datetime64
    """Start of the ride (``datetime64[s]``, UTC)."""
    time: np.ndarray
    """Times of the reference wind (``datetime64[s]``, UTC), shape (times,)."""
    reference: WindSeries
    """Reference wind (80 m) used."""
    table: TransferTable
    """Transfer function at each point."""
    rider_speed: np.ndarray
    """Wind speed at the cyclist [m/s], shape (points, times)."""
    rider_direction: np.ndarray
    """Wind direction at the cyclist [degrees], shape (points, times)."""
    headwind_grid: np.ndarray
    """Headwind [m/s] after the smoothing, shape (points, times). Negative:
    tailwind."""
    speed_factor_grid: np.ndarray
    """``K`` for the reference wind direction of each time, shape (points,
    times) (not smoothed)."""

    @property
    def end(self) -> np.datetime64:
        """Last time with wind data."""
        return self.time[-1]

    def covers(self, duration: float) -> bool:
        """True if there is wind data from the start to ``duration`` [s] later."""
        first = self.time[0] <= self.start
        last = self.start + np.timedelta64(int(math.ceil(duration)), "s") <= self.time[-1]
        return bool(first and last)

    def headwind(self, t: float, x: float) -> float:
        """Headwind [m/s] at ``t`` seconds after the start and distance ``x`` [m].

        Bilinear interpolation in distance and time. Outside the data, the
        nearest values are used. This is the ``headwind(t, x)`` function for
        :func:`vind.route.travel_time`.
        """
        return self._interpolate(self.headwind_grid, t, x)

    def headwind_along(self, x: np.ndarray, t: np.ndarray) -> np.ndarray:
        """Headwind at the points ``x`` [m] passed at times ``t`` [s]."""
        return np.array([self.headwind(float(ti), float(xi)) for xi, ti in zip(x, t, strict=True)])

    def speed_factor_along(self, x: np.ndarray, t: np.ndarray) -> np.ndarray:
        """``K`` at the points ``x`` [m] passed at times ``t`` [s]."""
        return np.array([
            self._interpolate(self.speed_factor_grid, float(ti), float(xi))
            for xi, ti in zip(x, t, strict=True)
        ])

    def _interpolate(self, grid: np.ndarray, t: float, x: float) -> float:
        i = int(np.clip(np.searchsorted(self.distance, x) - 1, 0, len(self.distance) - 2))
        fx = float(np.clip((x - self.distance[i]) / (self.distance[i + 1] - self.distance[i]), 0, 1))
        column = (1 - fx) * grid[i] + fx * grid[i + 1]
        if len(self.time) == 1:
            return float(column[0])
        seconds = (self.start - self.time[0]).astype(float) + t
        tt = (self.time - self.time[0]).astype(float)
        return float(np.interp(seconds, tt, column))


def reference_steps(start: datetime, duration: float, now: datetime) -> tuple[int, int]:
    """Open-Meteo step counts (past, forecast) that cover a ride.

    The steps are counted from the current 15-minute step (the first
    forecast step). One extra step is added at each end.
    """
    step = timedelta(seconds=STEP_SECONDS)
    current = now - timedelta(
        minutes=now.minute % 15, seconds=now.second, microseconds=now.microsecond
    )
    end = start + timedelta(seconds=duration)
    past = max(0, math.ceil((current - start) / step) + 1)
    forecast = max(1, math.ceil((end - current) / step) + 2)
    return past, forecast


def route_wind(
    lat: np.ndarray,
    lon: np.ndarray,
    distance: np.ndarray,
    start: datetime,
    *,
    duration: float = 4 * 3600.0,
    surface: UrbanSurface | None = None,
    reference: WindSeries | None = None,
    params: UrbanWindParameters | None = None,
    smoothing: float = 25.0,
    buffer: float | None = None,
    now: datetime | None = None,
) -> RouteWind:
    """Calculate the wind along a route for a ride that starts at ``start``.

    Args:
        lat, lon, distance: Profile points of the route (for example from
            :class:`vind.route.RouteProfile`).
        start: Start of the ride (time zone aware; naive is UTC).
        duration: Longest expected ride time [s]. The reference wind covers
            ``start`` to ``start + duration``.
        surface: Buildings and land cover. Downloaded from OSM if None.
        reference: Reference wind at 80 m. Downloaded from Open-Meteo if None.
        params: Parameters of the urban wind model.
        smoothing: Standard deviation [m] of the Gaussian smoothing of the
            headwind along the route (0: no smoothing). CHECK: the default
            (25 m, one profile step) is an estimate.
        buffer: Area around the route for the OSM download [m]. Default: the
            length of the upwind wedge plus the canyon search distance.
        now: The current time (for tests). Default: the real time.
    """
    params = params or UrbanWindParameters()
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    distance = np.asarray(distance, dtype=float)
    if start.tzinfo is None:
        start = start.replace(tzinfo=timezone.utc)
    bearing = path_bearings(lat, lon)

    if surface is None:
        if buffer is None:
            buffer = params.sector_length + params.canyon_search + 50.0
        surface = download_surface(route_polygon(RoutePoints(lat=lat, lon=lon), buffer))
    table = transfer_function(surface, lat, lon, bearing, params)

    if reference is None:
        past, forecast = reference_steps(start, duration, now or datetime.now(timezone.utc))
        mid = len(lat) // 2
        reference = open_meteo_reference_wind(
            float(lat[mid]), float(lon[mid]),
            past_minutely_15=past, forecast_minutely_15=forecast,
        )

    speed, direction = rider_wind(table, reference.speed, reference.direction)
    k, _ = table.at(reference.direction)
    head = speed * np.cos(np.radians(direction - bearing[:, None]))
    if smoothing > 0 and len(distance) > 1:
        step = float(np.median(np.diff(distance)))
        head = gaussian_filter1d(head, sigma=smoothing / step, axis=0, mode="nearest")
    start64 = np.datetime64(start.astimezone(timezone.utc).replace(tzinfo=None), "s")
    return RouteWind(
        distance=distance,
        bearing=bearing,
        start=start64,
        time=reference.time,
        reference=reference,
        table=table,
        rider_speed=speed,
        rider_direction=direction,
        headwind_grid=head,
        speed_factor_grid=k,
    )
