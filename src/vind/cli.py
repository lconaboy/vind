"""Command-line interface."""

from __future__ import annotations

import argparse
import csv
import shutil
import sys
from collections.abc import Sequence
from datetime import datetime, timezone

import numpy as np
import requests

from vind.departures import (
    departure_forecast,
    departure_times,
    plot_text,
    wind_duration,
)
from vind.matching import MatchingError
from vind.power import BIKE_PRESETS, cyclist_parameters
from vind.route import RouteProfile, TravelTime, profile_from_gpx, travel_time
from vind.route_wind import RouteWind, route_wind


def _format_duration(seconds: float) -> str:
    total = round(seconds)
    return f"{total // 3600}:{total % 3600 // 60:02d}:{total % 60:02d}"


def _write_profile(
    path: str, profile: RouteProfile, result: TravelTime, wind: RouteWind | None = None
) -> None:
    sim = result.simulation
    # Time and speed at each sample, from the simulation (distance is
    # monotonic in time because the speed stays positive).
    time = np.interp(profile.distance, sim.distance, sim.time)
    speed = np.interp(profile.distance, sim.distance, sim.speed)
    header = ["distance_m", "lat", "lon", "elevation_m", "gradient", "time_s", "speed_m_s"]
    columns = [profile.distance, profile.lat, profile.lon, profile.elevation,
               profile.gradient, time, speed]
    formats = ["{:.1f}", "{:.6f}", "{:.6f}", "{:.1f}", "{:.4f}", "{:.1f}", "{:.2f}"]
    if wind is not None:
        header += ["headwind_m_s", "wind_speed_factor_K"]
        columns += [wind.headwind_along(profile.distance, time),
                    wind.speed_factor_along(profile.distance, time)]
        formats += ["{:.2f}", "{:.3f}"]
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(header)
        for row in zip(*columns, strict=True):
            writer.writerow([fmt.format(v) for fmt, v in zip(formats, row, strict=True)])


_BIKE_NAMES = {
    "road": "road bike (Dahmen et al. 2011)",
    "city": "city bike (Gazelle Classic, Nexus 3 in gear 2)",
}


def _parse_start(text: str | None) -> datetime:
    """Start time from ISO 8601 text. With no time zone: local time."""
    if not text:
        return datetime.now(timezone.utc)
    t = datetime.fromisoformat(text)
    return t.astimezone(timezone.utc)


def _params(args: argparse.Namespace):
    changes = {
        name: value
        for name, value in (
            ("mass_bicycle", args.bike_mass),
            ("drag_coefficient", args.cd),
            ("frontal_area", args.area),
            ("rolling_resistance", args.crr),
        )
        if value is not None
    }
    return cyclist_parameters(args.mass, args.bike, **changes)


def _load_profile(args: argparse.Namespace) -> RouteProfile | None:
    """The route profile, or None after an error message."""
    try:
        return profile_from_gpx(args.route, buffer=args.buffer)
    except MatchingError as e:
        print(f"error: could not match the route to OpenStreetMap: {e}", file=sys.stderr)
    except requests.RequestException as e:
        print(f"error: could not download the OpenStreetMap network: {e}", file=sys.stderr)
    return None


def _print_route(profile: RouteProfile, args: argparse.Namespace, params) -> None:
    print(f"Distance:  {profile.length / 1000:.2f} km")
    print(f"Climb:     {profile.elevation_gain:.0f} m")
    print(f"Descent:   {profile.elevation_loss:.0f} m")
    print(f"Power:     {args.power:.0f} W")
    print(f"Bike:      {_BIKE_NAMES[args.bike]}, {params.mass_bicycle:g} kg, "
          f"drag area {params.drag_area:.2f} m^2, rolling {params.rolling_resistance:g}")


def _time_command(args: argparse.Namespace) -> int:
    params = _params(args)
    profile = _load_profile(args)
    if profile is None:
        return 1
    max_speed = args.max_speed / 3.6 if args.max_speed else None
    result = travel_time(profile, params, args.power, max_speed=max_speed)
    still = result
    wind = None
    if args.wind:
        start = _parse_start(args.start)
        try:
            wind = route_wind(
                profile.lat, profile.lon, profile.distance, start,
                duration=max(2.0 * still.time, 3600.0),
            )
        except requests.RequestException as e:
            print(f"error: could not download the wind or the buildings: {e}", file=sys.stderr)
            return 1
        result = travel_time(profile, params, args.power, max_speed=max_speed,
                             headwind=wind.headwind)
        if not wind.covers(result.time):
            print("warning: the wind data does not cover the full ride; the nearest "
                  "values were used", file=sys.stderr)

    _print_route(profile, args, params)
    if wind is not None:
        local = wind.start.astype(datetime).replace(tzinfo=timezone.utc).astimezone()
        j = int(np.argmin(np.abs((wind.time - wind.start).astype(float))))
        sim = result.simulation
        head = wind.headwind_along(profile.distance,
                                   np.interp(profile.distance, sim.distance, sim.time))
        print(f"Start:     {local:%Y-%m-%d %H:%M %Z}")
        print(f"Wind:      {wind.reference.speed[j]:.1f} m/s from "
              f"{wind.reference.direction[j]:.0f} deg at 80 m; "
              f"at the cyclist {head.mean():+.1f} m/s headwind (mean)")
    print(f"Time:      {_format_duration(result.time)}")
    print(f"Speed:     {result.average_speed * 3.6:.1f} km/h (average)")
    if wind is not None:
        delay = result.time - still.time
        print(f"No wind:   {_format_duration(still.time)} "
              f"(wind {'delay' if delay >= 0 else 'gain'} {_format_duration(abs(delay))})")
    if args.output:
        _write_profile(args.output, profile, result, wind)
        print(f"Profile written to {args.output}")
    return 0


def _signed_duration(seconds: float) -> str:
    return ("+" if seconds >= 0 else "-") + _format_duration(abs(seconds))


def _forecast_command(args: argparse.Namespace) -> int:
    params = _params(args)
    profile = _load_profile(args)
    if profile is None:
        return 1
    max_speed = args.max_speed / 3.6 if args.max_speed else None
    start = _parse_start(args.start)
    try:
        departures = departure_times(start, args.hours, args.step)
    except ValueError as e:
        print(f"error: {e}", file=sys.stderr)
        return 1
    still = travel_time(profile, params, args.power, max_speed=max_speed).time
    try:
        wind = route_wind(profile.lat, profile.lon, profile.distance, start,
                          duration=wind_duration(args.hours, still))
    except requests.RequestException as e:
        print(f"error: could not download the wind or the buildings: {e}", file=sys.stderr)
        return 1
    fc = departure_forecast(profile, params, args.power, wind, departures, max_speed=max_speed)

    def local(i: int) -> datetime:
        return fc.departure[i].astype(datetime).replace(tzinfo=timezone.utc).astimezone()

    _print_route(profile, args, params)
    print(f"No wind:   {_format_duration(fc.time_without_wind)}")
    print(f"Now:       {local(0):%a %H:%M %Z}  {_format_duration(fc.time[0])} "
          f"(wind {_signed_duration(fc.wind_delay[0])})")
    for label, i in (("Fastest", fc.best), ("Slowest", fc.worst)):
        print(f"{label + ':':10s} {local(i):%a %H:%M %Z}  {_format_duration(fc.time[i])} "
              f"(wind {_signed_duration(fc.wind_delay[i])}, "
              f"{_signed_duration(fc.change[i])} against now)")
    if not fc.covered.all():
        print(f"warning: the wind data does not cover {int((~fc.covered).sum())} of the "
              f"{len(fc.covered)} departures; the nearest values were used", file=sys.stderr)
    if not args.no_plot:
        size = shutil.get_terminal_size((100, 24))
        width = args.width or min(size.columns, 120)
        height = args.height or max(12, min(size.lines - 10, 24))
        print()
        print(plot_text(fc, width=width, height=height, colorless=not sys.stdout.isatty()))
    if args.output:
        with open(args.output, "w", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(["departure_utc", "departure_local", "time_s", "wind_delay_s",
                             "change_s", "wind_covered"])
            for i in range(len(fc.departure)):
                writer.writerow([f"{fc.departure[i]}Z", local(i).isoformat(timespec="minutes"),
                                 f"{fc.time[i]:.1f}", f"{fc.wind_delay[i]:.1f}",
                                 f"{fc.change[i]:.1f}", int(fc.covered[i])])
        print(f"Forecast written to {args.output}")
    return 0


def _add_rider_arguments(t: argparse.ArgumentParser) -> None:
    t.add_argument("route", help="GPX file (track, route or waypoints)")
    t.add_argument("--power", type=float, required=True, help="pedal power [W]")
    t.add_argument("--mass", type=float, required=True, help="cyclist mass [kg]")
    t.add_argument("--bike", choices=sorted(BIKE_PRESETS), default="road",
                   help="bicycle type: road (racing road bike, the default) or city "
                        "(classic Dutch city bike, upright, Nexus 3 hub in gear 2). "
                        "The options below change single values of the preset")
    t.add_argument("--bike-mass", type=float, default=None,
                   help="bicycle mass [kg] (road: 10.6, city: 22)")
    t.add_argument("--cd", type=float, default=None, help="drag coefficient (road: 0.7, city: 1.0)")
    t.add_argument("--area", type=float, default=None,
                   help="frontal area [m^2] (road: 0.4, city: 0.6)")
    t.add_argument("--crr", type=float, default=None,
                   help="rolling friction factor (road: 0.004, city: 0.007)")
    t.add_argument("--max-speed", type=float, default=None, help="brake above this speed [km/h]")
    t.add_argument("--buffer", type=float, default=500.0,
                   help="network area around the route [m] (default: 500)")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="vind", description="Wind and travel time for cycling routes."
    )
    sub = parser.add_subparsers(dest="command", required=True)

    t = sub.add_parser(
        "time",
        help="time to ride a route at constant power",
        description=(
            "Match a GPX route to the OpenStreetMap cycling network, find its "
            "elevation profile, and calculate the time to ride it at constant power."
        ),
    )
    _add_rider_arguments(t)
    t.add_argument("--wind", action="store_true",
                   help="include the wind (Open-Meteo forecast and buildings from OSM)")
    t.add_argument("--start", default=None,
                   help="start of the ride, ISO 8601, e.g. 2026-12-10T08:00 "
                        "(local time if no time zone; default: now)")
    t.add_argument("-o", "--output", help="write the profile to this CSV file")
    t.set_defaults(func=_time_command)

    f = sub.add_parser(
        "forecast",
        help="change of the journey time due to the wind, against the departure time",
        description=(
            "Calculate the time to ride a route with the forecast wind for a range of "
            "departure times, and plot the change of the journey time against leaving "
            "now (or at --start) in the terminal."
        ),
    )
    _add_rider_arguments(f)
    f.add_argument("--start", default=None,
                   help="first departure, ISO 8601 (local time if no time zone; default: now)")
    f.add_argument("--hours", type=float, default=24.0,
                   help="departures from the first one to this many hours later (default: 24)")
    f.add_argument("--step", type=float, default=15.0,
                   help="minutes between departures (default: 15)")
    f.add_argument("--width", type=int, default=None, help="plot width [columns] (default: terminal)")
    f.add_argument("--height", type=int, default=None, help="plot height [rows] (default: terminal)")
    f.add_argument("--no-plot", action="store_true", help="do not draw the plot")
    f.add_argument("-o", "--output", help="write the departures and journey times to this CSV file")
    f.set_defaults(func=_forecast_command)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
