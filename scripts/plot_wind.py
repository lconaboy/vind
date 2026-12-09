"""Plot the past and future 15-minute wind at a point, from Open-Meteo.

The script gets the terrain elevation of the point from the Open-Meteo
elevation API (vind.elevation), then the wind interpolated to the point
(vind.wind), and plots the wind speed, the gusts and the direction.

Usage:
    uv run python scripts/plot_wind.py [--lat 55.6615555] [--lon 12.6075816]
        [--height 10] [--past-hours 24] [--future-hours 48] [-o wind.png]
"""

from __future__ import annotations

import argparse
from collections.abc import Sequence
from datetime import datetime, timezone
from zoneinfo import ZoneInfo

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

from vind.elevation import open_meteo_elevation
from vind.wind import WindSeries, open_meteo_wind

STEPS_PER_HOUR = 4


def plot(series: WindSeries, path: str | None) -> None:
    tz = ZoneInfo(series.timezone)
    times = [
        datetime.fromtimestamp(t, timezone.utc).astimezone(tz)
        for t in series.time.astype("int64")
    ]
    now = datetime.now(timezone.utc).astimezone(tz)

    fig, (ax_speed, ax_dir) = plt.subplots(
        2, 1, sharex=True, figsize=(11, 7), height_ratios=[2, 1], layout="constrained"
    )
    ax_speed.plot(times, series.speed, label="Wind speed", color="tab:blue")
    ax_speed.plot(times, series.gusts, label="Gusts", color="tab:orange")
    ax_speed.set_ylabel("Speed [m/s]")
    ax_speed.set_ylim(bottom=0)
    ax_speed.legend(loc="upper left")

    ax_dir.scatter(times, series.direction, s=6, color="tab:green")
    ax_dir.set_ylabel("Direction (from)")
    ax_dir.set_ylim(0, 360)
    ax_dir.set_yticks([0, 90, 180, 270, 360], ["N", "E", "S", "W", "N"])

    for ax in (ax_speed, ax_dir):
        ax.axvspan(times[0], now, color="0.9", zorder=0)
        ax.axvline(now, color="0.3", linestyle="--", linewidth=1)
        ax.grid(alpha=0.3)
    ax_speed.text(now, 1.01, " now", transform=ax_speed.get_xaxis_transform(),
                  ha="left", va="bottom", fontsize=9)

    ax_dir.xaxis.set_major_formatter(mdates.DateFormatter("%a %H:%M", tz=tz))
    ax_dir.set_xlabel(f"Time ({series.timezone})")
    elevation = "" if series.elevation is None else f", terrain {series.elevation:.0f} m"
    fig.suptitle(
        f"Wind at {series.lat:.5f}, {series.lon:.5f}{elevation}, "
        f"{series.height:g} m above ground (Open-Meteo, 15 min)"
    )
    if path:
        fig.savefig(path, dpi=150)
        print(f"Wrote {path}")
    else:
        plt.show()


def main(argv: Sequence[str] | None = None) -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("--lat", type=float, default=55.6615555)
    parser.add_argument("--lon", type=float, default=12.6075816)
    parser.add_argument("--height", type=float, default=10.0,
                        help="height above the ground [m] (default 10)")
    parser.add_argument("--past-hours", type=float, default=24.0)
    parser.add_argument("--future-hours", type=float, default=48.0)
    parser.add_argument("-o", "--output", help="image file (default: show a window)")
    args = parser.parse_args(argv)

    elevation = float(open_meteo_elevation([args.lat], [args.lon])[0])
    series = open_meteo_wind(
        args.lat,
        args.lon,
        elevation,
        height=args.height,
        past_minutely_15=round(args.past_hours * STEPS_PER_HOUR),
        forecast_minutely_15=round(args.future_hours * STEPS_PER_HOUR),
    )
    print(f"Terrain elevation: {elevation:.0f} m")
    # The current step is the last step that starts before now.
    now = np.datetime64(int(datetime.now(timezone.utc).timestamp()), "s")
    i = max(int(np.searchsorted(series.time, now, side="right")) - 1, 0)
    print(f"Now: speed {series.speed[i]:.1f} m/s, gusts {series.gusts[i]:.1f} m/s, "
          f"direction {series.direction[i]:.0f} deg")
    plot(series, args.output)


if __name__ == "__main__":
    main()
