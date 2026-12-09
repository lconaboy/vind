"""Terrain elevation from the Open-Meteo elevation API.

OpenStreetMap does not hold usable elevation data. Open-Meteo serves the
Copernicus DEM GLO-90 terrain model (90 m resolution). See
https://open-meteo.com/en/docs/elevation-api.

Terrain elevation is the height of the ground. On bridges and in tunnels
the road is not at ground level; :mod:`vind.route` handles that.
"""

from __future__ import annotations

import time
from collections.abc import Callable
from typing import Any

import numpy as np
import requests
from numpy.typing import ArrayLike

OPEN_METEO_ELEVATION_URL = "https://api.open-meteo.com/v1/elevation"
MAX_POINTS_PER_REQUEST = 100

ElevationFunction = Callable[[np.ndarray, np.ndarray], np.ndarray]
"""Signature of an elevation source: ``f(lat, lon) -> elevation [m]``."""


def open_meteo_elevation(
    lat: ArrayLike,
    lon: ArrayLike,
    *,
    session: requests.Session | None = None,
    url: str = OPEN_METEO_ELEVATION_URL,
    timeout: float = 30.0,
    retries: int = 3,
) -> np.ndarray:
    """Terrain elevation [m] at each point, from Open-Meteo.

    Points are sent in batches of 100, the maximum per request.
    """
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    lon = np.atleast_1d(np.asarray(lon, dtype=float))
    if lat.shape != lon.shape:
        raise ValueError("lat and lon must have the same shape")
    http = session or requests.Session()
    out = np.empty(len(lat))
    for start in range(0, len(lat), MAX_POINTS_PER_REQUEST):
        stop = start + MAX_POINTS_PER_REQUEST
        params = {
            "latitude": ",".join(f"{v:.5f}" for v in lat[start:stop]),
            "longitude": ",".join(f"{v:.5f}" for v in lon[start:stop]),
        }
        out[start:stop] = _get(http, url, params, timeout, retries)
    return out


def _get(
    http: requests.Session, url: str, params: dict, timeout: float, retries: int
) -> list[float]:
    values = get_json(http, url, params, timeout, retries)["elevation"]
    if len(values) != len(params["latitude"].split(",")):
        raise RuntimeError("Open-Meteo returned the wrong number of elevations")
    return values


def get_json(
    http: requests.Session, url: str, params: dict, timeout: float, retries: int
) -> Any:
    """GET an Open-Meteo endpoint and return the decoded JSON.

    Rate limits (HTTP 429) and server errors are retried with exponential
    backoff. Other errors raise at once.
    """
    for attempt in range(retries + 1):
        response = http.get(url, params=params, timeout=timeout)
        if response.status_code == 429 or response.status_code >= 500:
            if attempt < retries:
                time.sleep(2**attempt)
                continue
        response.raise_for_status()
        return response.json()
    raise AssertionError("unreachable")
