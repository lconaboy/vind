import csv
from datetime import datetime, timedelta, timezone

import numpy as np
import pytest

from test_route_wind import T0, profile, wind_for
from vind import cli
from vind import departures as dp
from vind.power import cyclist_parameters

RIDER = cyclist_parameters(70.0, "city")


def test_departure_times():
    t = dp.departure_times(T0, 2.0, 30.0)
    assert len(t) == 5
    assert t[0] == np.datetime64("2026-12-10T08:00:00")
    assert (t[1] - t[0]) == np.timedelta64(1800, "s")
    assert len(dp.departure_times(T0, 0.0, 15.0)) == 1
    with pytest.raises(ValueError):
        dp.departure_times(T0, 1.0, 0.0)


def rising_headwind(p, hours=8):
    """Headwind from the east (the route goes east), rising from 0 to 10 m/s."""
    n = hours * 4 + 1
    return wind_for(p, list(np.linspace(0, 10, n)), [90] * n)


def test_forecast_follows_the_wind():
    p = profile(n=201)  # 5 km to the east
    wind = rising_headwind(p)
    deps = dp.departure_times(T0, 4.0, 60.0)
    fc = dp.departure_forecast(p, RIDER, 100.0, wind, deps)
    assert fc.change[0] == 0.0
    assert np.all(np.diff(fc.time) > 0)  # more headwind later
    assert fc.best == 0 and fc.worst == len(deps) - 1
    assert fc.wind_delay[0] > 0  # the wind starts at 0 but rises during the ride
    assert fc.covered.all()


def test_forecast_marks_departures_without_wind_data():
    p = profile(n=201)
    wind = wind_for(p, [5, 5], [90, 90])  # 15 minutes of data only
    fc = dp.departure_forecast(p, RIDER, 100.0, wind, dp.departure_times(T0, 1.0, 30.0))
    assert not fc.covered.any()


def test_wind_duration():
    assert dp.wind_duration(24, 1000) == 24 * 3600 + 3600
    assert dp.wind_duration(1, 4000) == 3600 + 8000


def test_plot_text():
    p = profile(n=201)
    fc = dp.departure_forecast(p, RIDER, 100.0, rising_headwind(p),
                               dp.departure_times(T0, 4.0, 30.0))
    text = dp.plot_text(fc, width=70, height=14, tz=timezone.utc)
    assert "Journey time change due to wind" in text
    assert "08:00" in text and "12:00" in text
    assert "\x1b[" not in text  # colorless
    lines = text.splitlines()
    assert max(len(line) for line in lines) <= 70


def test_plot_text_single_departure_and_no_change():
    p = profile(n=41)
    fc = dp.departure_forecast(p, RIDER, 100.0, wind_for(p, [0, 0], [90, 90]),
                               dp.departure_times(T0, 0.0, 15.0))
    assert "departure" in dp.plot_text(fc, width=50, height=10, tz=timezone.utc)


def test_cli_forecast(monkeypatch, tmp_path, capsys):
    p = profile(n=201)
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: p)
    calls = []

    def fake_route_wind(lat, lon, distance, start, duration):
        calls.append((start, duration))
        return rising_headwind(p, hours=10)

    monkeypatch.setattr(cli, "route_wind", fake_route_wind)
    out = tmp_path / "f.csv"
    code = cli.main(["forecast", "r.gpx", "--power", "100", "--mass", "70", "--bike", "city",
                     "--start", "2026-12-10T08:00+00:00", "--hours", "4", "--step", "60",
                     "--width", "70", "--height", "14", "-o", str(out)])
    assert code == 0
    start, duration = calls[0]
    assert start == T0 and duration >= 4 * 3600
    text = capsys.readouterr().out
    assert "Now:" in text and "Fastest:" in text and "Slowest:" in text
    assert "Journey time change due to wind" in text
    rows = list(csv.DictReader(out.open()))
    assert len(rows) == 5
    assert rows[0]["departure_utc"] == "2026-12-10T08:00:00Z"
    assert float(rows[0]["change_s"]) == 0.0
    assert float(rows[-1]["change_s"]) > 0


def test_cli_forecast_no_plot(monkeypatch, capsys):
    p = profile(n=41)
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: p)
    monkeypatch.setattr(cli, "route_wind",
                        lambda lat, lon, distance, start, duration: wind_for(p, [3] * 20, [90] * 20))
    assert cli.main(["forecast", "r.gpx", "--power", "100", "--mass", "70", "--hours", "1",
                     "--start", "2026-12-10T08:00+00:00", "--no-plot"]) == 0
    assert "Journey time change" not in capsys.readouterr().out


def test_cli_forecast_bad_step(monkeypatch, capsys):
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: profile(n=41))
    assert cli.main(["forecast", "r.gpx", "--power", "100", "--mass", "70", "--step", "0"]) == 1
    assert "error" in capsys.readouterr().err


def test_signed_runs_split_at_zero():
    runs = dp.signed_runs(np.array([0.0, 1.0, 2.0, 3.0]), np.array([0.0, 1.0, -1.0, -2.0]))
    assert runs == [([0.0, 1.0, 1.5], [0.0, 1.0, 0.0], 1),
                    ([1.5, 2.0, 3.0], [0.0, -1.0, -2.0], -1)]
    # Starting with a negative change; a flat zero takes the neighbour's sign.
    runs = dp.signed_runs(np.array([0.0, 1.0, 2.0]), np.array([0.0, 0.0, -1.0]))
    assert [r[2] for r in runs] == [-1]
    assert dp.signed_runs(np.array([0.0]), np.array([-0.5])) == [([0.0], [-0.5], -1)]
    assert dp.signed_runs(np.array([0.0, 1.0]), np.array([0.0, 0.0]))[0][2] == 1


def forecast_with_both_signs():
    t = np.datetime64("2026-12-10T08:00") + np.arange(9) * np.timedelta64(900, "s")
    change = np.array([0, 30, 60, 20, -30, -60, -20, 10, 40.0])
    return dp.DepartureForecast(departure=t, time=1000 + change, time_without_wind=900.0,
                                covered=np.ones(9, dtype=bool))


def test_plot_colors_red_positive_green_negative():
    import re

    text = dp.plot_text(forecast_with_both_signs(), width=60, height=12, tz=timezone.utc,
                        colorless=False)
    colors = set(re.findall(r"\x1b\[38;5;(\d+)m(?:\x1b\[[0-9;]*m)*[\u2801-\u28ff]", text))
    assert colors == {"1", "2"}  # ANSI red and green


def test_plot_has_no_zero_line():
    text = dp.plot_text(forecast_with_both_signs(), width=60, height=12, tz=timezone.utc)
    rows = text.splitlines()
    top = next(i for i, r in enumerate(rows) if "┌" in r)
    bottom = next(i for i, r in enumerate(rows) if "└" in r)
    for row in rows[top + 1:bottom]:
        inside = row[row.index(row.lstrip()[0]) + 1:].rstrip()  # after the tick label
        assert "─" not in inside[1:-1]


def test_forecast_defaults_two_hours():
    args = cli.build_parser().parse_args(["forecast", "r.gpx", "--power", "100", "--mass", "70"])
    assert args.hours == 2.0 and args.step == 5.0
