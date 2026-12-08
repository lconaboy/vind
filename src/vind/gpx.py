"""Read route points from GPX files."""

from __future__ import annotations

from dataclasses import dataclass
from os import PathLike

import gpxpy
import numpy as np


@dataclass(frozen=True)
class RoutePoints:
    """An ordered sequence of geographic points that describes a route."""

    lat: np.ndarray
    """Latitude [degrees]."""
    lon: np.ndarray
    """Longitude [degrees]."""
    elevation: np.ndarray | None = None
    """Elevation [m] from the file, if every point has one."""

    def __post_init__(self) -> None:
        if self.lat.shape != self.lon.shape or self.lat.ndim != 1:
            raise ValueError("lat and lon must be 1-D arrays of equal length")
        if len(self.lat) < 2:
            raise ValueError("a route needs at least two points")

    def __len__(self) -> int:
        return len(self.lat)


def read_gpx(path: str | PathLike[str]) -> RoutePoints:
    """Read the points of a GPX file.

    Track points (``trkpt``) are used if present, concatenating all tracks
    and segments in file order. Otherwise route points (``rtept``) are used,
    and finally waypoints (``wpt``).
    """
    with open(path, encoding="utf-8") as f:
        gpx = gpxpy.parse(f)

    points = [p for t in gpx.tracks for s in t.segments for p in s.points]
    if not points:
        points = [p for r in gpx.routes for p in r.points]
    if not points:
        points = list(gpx.waypoints)
    if len(points) < 2:
        raise ValueError(f"{path}: GPX file has fewer than two points")

    lat = np.array([p.latitude for p in points], dtype=float)
    lon = np.array([p.longitude for p in points], dtype=float)
    elevations = [p.elevation for p in points]
    elevation = (
        np.array(elevations, dtype=float)
        if all(e is not None for e in elevations)
        else None
    )
    return RoutePoints(lat=lat, lon=lon, elevation=elevation)
