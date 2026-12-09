"""Weather observations from the open data API of DMI (Danish Meteorological Institute).

Used to validate the wind model (``scripts/validate_dmi.py``). See
https://opendatadocs.dmi.govcloud.dk/en/APIs/Meteorological_Observation_API.
The API needs no key.

The wind observations (``wind_speed``, ``wind_dir``) are 10-minute means at
the height of the anemometer of the station.
"""

from __future__ import annotations

from datetime import datetime, timezone

import numpy as np
import requests

from vind.elevation import get_json

DMI_OBSERVATION_URL = "https://opendataapi.dmi.dk/v2/metObs/collections/observation/items"
PAGE_SIZE = 10_000


def _iso(t: datetime) -> str:
    return t.astimezone(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def dmi_observations(
    station_id: str,
    parameter: str,
    start: datetime,
    end: datetime,
    *,
    session: requests.Session | None = None,
    url: str = DMI_OBSERVATION_URL,
    timeout: float = 60.0,
    retries: int = 3,
) -> tuple[np.ndarray, np.ndarray]:
    """Observations of one parameter at one station, from ``start`` to ``end``.

    Returns the times (``datetime64[s]``, UTC, sorted) and the values. Pages
    of results are followed with the ``next`` links of the API.
    """
    http = session or requests.Session()
    params: dict | None = {
        "stationId": station_id,
        "parameterId": parameter,
        "datetime": f"{_iso(start)}/{_iso(end)}",
        "limit": PAGE_SIZE,
    }
    times: list[str] = []
    values: list[float] = []
    next_url: str | None = url
    while next_url:
        payload = get_json(http, next_url, params or {}, timeout, retries)
        for feature in payload.get("features", []):
            p = feature["properties"]
            times.append(p["observed"])
            values.append(p["value"])
        next_url = next(
            (link["href"] for link in payload.get("links", []) if link.get("rel") == "next"),
            None,
        )
        if not payload.get("features"):
            next_url = None
        params = None  # the next link contains all the parameters
    t = np.array([np.datetime64(s.replace("Z", ""), "s") for s in times], dtype="datetime64[s]")
    v = np.array(values, dtype=float)
    order = np.argsort(t)
    t, v = t[order], v[order]
    # Remove duplicates (the same time on two pages).
    keep = np.concatenate([[True], t[1:] != t[:-1]]) if len(t) else np.array([], dtype=bool)
    return t[keep], v[keep]


def hourly_means(time: np.ndarray, value: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean of the values in each hour (the hour that contains the time).

    NaN values are left out. Hours with no values are left out.
    """
    hours = time.astype("datetime64[h]")
    ok = np.isfinite(value)
    hours, value = hours[ok], value[ok]
    unique, inverse = np.unique(hours, return_inverse=True)
    sums = np.bincount(inverse, weights=value, minlength=len(unique))
    counts = np.bincount(inverse, minlength=len(unique))
    return unique.astype("datetime64[s]"), sums / counts


def hourly_mean_direction(time: np.ndarray, direction: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Mean direction [degrees] in each hour, as the mean of unit vectors."""
    rad = np.radians(direction)
    t, east = hourly_means(time, np.sin(rad))
    _, north = hourly_means(time, np.cos(rad))
    return t, (np.degrees(np.arctan2(east, north)) + 360.0) % 360.0
