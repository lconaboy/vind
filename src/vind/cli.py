"""Command-line interface."""

from __future__ import annotations

import argparse
import csv
import sys
from collections.abc import Sequence

import numpy as np

from vind.matching import MatchingError
from vind.power import CyclistParameters
from vind.route import RouteProfile, TravelTime, profile_from_gpx, travel_time


def _format_duration(seconds: float) -> str:
    total = round(seconds)
    return f"{total // 3600}:{total % 3600 // 60:02d}:{total % 60:02d}"


def _write_profile(path: str, profile: RouteProfile, result: TravelTime) -> None:
    sim = result.simulation
    with open(path, "w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["distance_m", "lat", "lon", "elevation_m", "gradient", "time_s", "speed_m_s"]
        )
        # Time and speed at each sample, from the simulation (distance is
        # monotonic in time because the speed stays positive).
        time = np.interp(profile.distance, sim.distance, sim.time)
        speed = np.interp(profile.distance, sim.distance, sim.speed)
        for row in zip(
            profile.distance, profile.lat, profile.lon, profile.elevation,
            profile.gradient, time, speed, strict=True,
        ):
            d, lat, lon, ele, grad, t, v = row
            writer.writerow(
                [f"{d:.1f}", f"{lat:.6f}", f"{lon:.6f}", f"{ele:.1f}",
                 f"{grad:.4f}", f"{t:.1f}", f"{v:.2f}"]
            )


def _time_command(args: argparse.Namespace) -> int:
    params = CyclistParameters(
        mass_cyclist=args.mass,
        mass_bicycle=args.bike_mass,
        drag_coefficient=args.cd,
        frontal_area=args.area,
        rolling_resistance=args.crr,
    )
    try:
        profile = profile_from_gpx(args.route, buffer=args.buffer)
    except MatchingError as e:
        print(f"error: could not match the route to OpenStreetMap: {e}", file=sys.stderr)
        return 1
    max_speed = args.max_speed / 3.6 if args.max_speed else None
    result = travel_time(profile, params, args.power, max_speed=max_speed)

    print(f"Distance:  {profile.length / 1000:.2f} km")
    print(f"Climb:     {profile.elevation_gain:.0f} m")
    print(f"Descent:   {profile.elevation_loss:.0f} m")
    print(f"Power:     {args.power:.0f} W")
    print(f"Time:      {_format_duration(result.time)}")
    print(f"Speed:     {result.average_speed * 3.6:.1f} km/h (average)")
    if args.output:
        _write_profile(args.output, profile, result)
        print(f"Profile written to {args.output}")
    return 0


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
    t.add_argument("route", help="GPX file (track, route or waypoints)")
    t.add_argument("--power", type=float, required=True, help="pedal power [W]")
    t.add_argument("--mass", type=float, required=True, help="cyclist mass [kg]")
    t.add_argument("--bike-mass", type=float, default=10.6, help="bicycle mass [kg] (default: 10.6)")
    t.add_argument("--cd", type=float, default=0.7, help="drag coefficient (default: 0.7)")
    t.add_argument("--area", type=float, default=0.4, help="frontal area [m^2] (default: 0.4)")
    t.add_argument("--crr", type=float, default=0.004, help="rolling friction factor (default: 0.004)")
    t.add_argument("--max-speed", type=float, default=None, help="brake above this speed [km/h]")
    t.add_argument("--buffer", type=float, default=500.0, help="network area around the route [m] (default: 500)")
    t.add_argument("-o", "--output", help="write the profile to this CSV file")
    t.set_defaults(func=_time_command)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    sys.exit(main())
