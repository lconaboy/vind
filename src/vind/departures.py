"""Journey time as a function of the departure time.

For a range of departure times, the module calculates the time to ride a
route with the forecast wind (:mod:`vind.route_wind`), and the change of
the journey time compared with leaving at the first departure time ("now").
Without wind the journey time does not depend on the departure time, so the
change is only due to the wind.

The wind along the route (``K`` and ``D`` at each point) is calculated one
time. For each departure, only the start time of the
:class:`~vind.route_wind.RouteWind` changes.
"""

from __future__ import annotations

import dataclasses
import math
from dataclasses import dataclass
from datetime import datetime, timedelta, timezone

import numpy as np

from vind.power import CyclistParameters
from vind.route import RouteProfile, travel_time
from vind.route_wind import RouteWind


@dataclass(frozen=True)
class DepartureForecast:
    """Journey times for a range of departure times."""

    departure: np.ndarray
    """Departure times (``datetime64[s]``, UTC)."""
    time: np.ndarray
    """Journey time with the wind [s], for each departure."""
    time_without_wind: float
    """Journey time with no wind [s]."""
    covered: np.ndarray
    """True if the wind data covers the full ride of the departure."""

    @property
    def wind_delay(self) -> np.ndarray:
        """Journey time with wind minus journey time with no wind [s]."""
        return self.time - self.time_without_wind

    @property
    def change(self) -> np.ndarray:
        """Journey time minus the journey time of the first departure [s]."""
        return self.time - self.time[0]

    @property
    def best(self) -> int:
        """Index of the fastest departure."""
        return int(np.argmin(self.time))

    @property
    def worst(self) -> int:
        """Index of the slowest departure."""
        return int(np.argmax(self.time))


def departure_times(start: datetime, hours: float, step_minutes: float) -> np.ndarray:
    """Departure times from ``start`` to ``start + hours``, every ``step_minutes``."""
    if hours < 0 or step_minutes <= 0:
        raise ValueError("hours must not be negative and step_minutes must be positive")
    if start.tzinfo is None:
        start = start.replace(tzinfo=timezone.utc)
    n = int(math.floor(hours * 60 / step_minutes + 1e-9)) + 1
    t0 = np.datetime64(start.astimezone(timezone.utc).replace(tzinfo=None), "s")
    return t0 + np.arange(n) * np.timedelta64(int(round(step_minutes * 60)), "s")


def departure_forecast(
    profile: RouteProfile,
    params: CyclistParameters,
    power: float,
    wind: RouteWind,
    departures: np.ndarray,
    *,
    max_speed: float | None = None,
) -> DepartureForecast:
    """Journey time for each departure time.

    ``wind`` must cover the departures and the rides (see
    :func:`vind.route_wind.route_wind`, argument ``duration``); outside its
    data, the nearest wind values are used and ``covered`` is False.
    """
    still = travel_time(profile, params, power, max_speed=max_speed).time
    times = np.empty(len(departures))
    covered = np.empty(len(departures), dtype=bool)
    for i, dep in enumerate(departures):
        w = dataclasses.replace(wind, start=np.datetime64(dep, "s"))
        times[i] = travel_time(profile, params, power, max_speed=max_speed,
                               headwind=w.headwind).time
        covered[i] = w.covers(times[i])
    return DepartureForecast(
        departure=np.asarray(departures, dtype="datetime64[s]"),
        time=times,
        time_without_wind=float(still),
        covered=covered,
    )


def wind_duration(hours: float, ride_seconds: float) -> float:
    """Length [s] of wind data needed for departures over ``hours`` and rides
    of about ``ride_seconds`` (with a margin for the slower rides)."""
    return hours * 3600.0 + max(2.0 * ride_seconds, 3600.0)


_COLORS = {1: "red", -1: "green"}
"""Colors of the plot: longer journeys (positive change) red, shorter green."""


def signed_runs(x: np.ndarray, y: np.ndarray) -> list[tuple[list[float], list[float], int]]:
    """Split a curve into runs of the same sign, for coloring.

    Where the curve crosses zero, the crossing point is added to the two
    runs, so that they join. Returns (x, y, sign) for each run, with sign +1
    (positive) or -1 (negative). A flat part at zero takes the sign of the
    run before it (or after it, at the start); a curve that is zero
    everywhere is one positive run.
    """
    x = [float(v) for v in x]
    y = [float(v) for v in y]
    if len(x) == 1:
        return [(x, y, -1 if y[0] < 0 else 1)]
    # Points with the zero crossings added.
    px, py = [x[0]], [y[0]]
    for i in range(1, len(x)):
        if py[-1] * y[i] < 0:
            xc = px[-1] + (x[i] - px[-1]) * py[-1] / (py[-1] - y[i])
            px.append(xc)
            py.append(0.0)
        px.append(x[i])
        py.append(y[i])
    # Sign of each segment from its middle; zero segments take a neighbour's sign.
    signs = [int(np.sign(py[i] + py[i + 1])) for i in range(len(px) - 1)]
    known = [s for s in signs if s != 0]
    fill = known[0] if known else 1
    for i, sg in enumerate(signs):
        if sg == 0:
            signs[i] = fill
        else:
            fill = sg
    runs: list[tuple[list[float], list[float], int]] = []
    for i, sg in enumerate(signs):
        if runs and runs[-1][2] == sg:
            runs[-1][0].append(px[i + 1])
            runs[-1][1].append(py[i + 1])
        else:
            runs.append(([px[i], px[i + 1]], [py[i], py[i + 1]], sg))
    return runs


def _local(t: np.datetime64, tz) -> datetime:
    return t.astype(datetime).replace(tzinfo=timezone.utc).astimezone(tz)


def _tick_hours(span: float, target: int) -> float:
    """Step [h] between time ticks: 0.25, 0.5, 1, 2, 3, 4, 6, 12 or 24 h."""
    for step in (0.25, 0.5, 1, 2, 3, 4, 6, 12, 24):
        if span / step <= target:
            return float(step)
    return 24.0 * math.ceil(span / 24.0 / target)


def _nice_step(span: float, target: int) -> float:
    raw = span / max(target, 1)
    if raw <= 0:
        return 1.0
    mag = 10 ** math.floor(math.log10(raw))
    for m in (1, 2, 2.5, 5, 10):
        if raw <= m * mag:
            return m * mag
    return 10 * mag


def plot_text(
    forecast: DepartureForecast,
    *,
    width: int = 80,
    height: int = 20,
    tz=None,
    colorless: bool = True,
) -> str:
    """Terminal plot (text) of the change of journey time against departure time.

    The y axis is the change compared with the first departure, in minutes:
    red where the journey is longer (positive), green where it is shorter
    (negative). There is no line at zero.
    The x axis is the departure time in the local time zone (``tz``; default:
    the time zone of the computer).
    """
    import plotext

    tz = tz or datetime.now().astimezone().tzinfo
    hours = (forecast.departure - forecast.departure[0]).astype(float) / 3600.0
    change = forecast.change / 60.0

    fig = plotext.figure
    fig.clear()
    fig.plot_size(width, height)
    for xs, ys, sign in signed_runs(hours, change):
        marker = plotext.marker("braille" if len(xs) > 1 else "o", pixel=_COLORS[sign])
        signal = fig.signal(list(xs), list(ys), marker=marker)
        fig.draw(signal.lines() if len(xs) > 1 else signal)

    span = float(hours[-1]) if len(hours) > 1 else 1.0
    step = _tick_hours(span, max(2, width // 12))
    first = _local(forecast.departure[0], tz)
    # Ticks on round local times (multiples of the step after midnight).
    since_midnight = first.hour + first.minute / 60 + first.second / 3600
    offset = (math.ceil(since_midnight / step - 1e-9) * step - since_midnight) % step
    xt = list(np.arange(offset, span + 1e-9, step))
    fig.ruler("x").ticks(xt, [f"{first + timedelta(hours=h):%H:%M}" for h in xt])

    lo, hi = float(min(change.min(), 0.0)), float(max(change.max(), 0.0))
    if hi - lo < 1e-9:
        lo, hi = lo - 0.5, hi + 0.5
    ystep = _nice_step(hi - lo, max(2, height // 4))
    yt = list(np.arange(math.floor(lo / ystep) * ystep, hi + ystep / 2, ystep))
    fig.ruler("y").ticks(yt, [f"{v:+g}" for v in yt])

    fig.title("Journey time change due to wind, vs leaving now [min]")
    fig.label(f"departure ({first:%Z})", "x")
    return fig.build().string(colorless=colorless)
