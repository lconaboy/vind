import csv
import math
from datetime import datetime, timezone

import numpy as np
import pytest
import shapely
from pyproj import CRS, Transformer

from vind import cli
from vind import buildings as bl
from vind import route_wind as rw
from vind.power import CyclistParameters
from vind.route import RouteProfile, travel_time
from vind.urban_wind import UrbanWindParameters
from vind.wind import WindSeries

T0 = datetime(2026, 12, 10, 8, 0, tzinfo=timezone.utc)
UTM = CRS("EPSG:32633")


def profile(n=81, spacing=25.0, lat=55.66, lon0=12.60):
    """A flat, straight route to the east."""
    d = np.arange(n) * spacing
    dlon = np.degrees(d / (6_371_000 * math.cos(math.radians(lat))))
    return RouteProfile(
        distance=d, lat=np.full(n, lat), lon=lon0 + dlon, elevation=np.zeros(n),
        gradient=np.zeros(n), on_structure=np.zeros(n, dtype=bool),
    )


def grass(p, crs=UTM):
    """Open grass (z0 = 0.03 m) around the route."""
    x, y = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(p.lon, p.lat)
    box = shapely.box(min(x) - 2000, min(y) - 2000, max(x) + 2000, max(y) + 2000)
    empty = np.array([], dtype=object)
    return bl.UrbanSurface(
        crs=crs, buildings=empty, heights=np.array([]), height_source=empty,
        land_cover=np.array([box], dtype=object), land_z0=np.array([0.03]),
    )


def reference(speeds, directions, start=T0):
    n = len(speeds)
    t0 = np.datetime64(start.replace(tzinfo=None), "s")
    return WindSeries(
        time=t0 + np.arange(n) * np.timedelta64(900, "s"),
        speed=np.asarray(speeds, dtype=float), direction=np.asarray(directions, dtype=float),
        gusts=np.asarray(speeds, dtype=float), lat=55.66, lon=12.6, elevation=None,
        height=80.0, timezone="UTC",
    )


def wind_for(p, speeds, directions, start=T0, crs=UTM, **kwargs):
    return rw.route_wind(
        p.lat, p.lon, p.distance, start,
        surface=grass(p, crs), reference=reference(speeds, directions), **kwargs,
    )


K_OPEN = math.log(1.2 / 0.03) / math.log(80 / 0.03)


def test_tailwind_and_headwind_on_open_ground():
    p = profile()
    tail = wind_for(p, [10, 10], [270, 270])  # west wind, riding east
    head = wind_for(p, [10, 10], [90, 90])
    np.testing.assert_allclose(tail.headwind_grid, -10 * K_OPEN, rtol=1e-3)
    np.testing.assert_allclose(head.headwind_grid, 10 * K_OPEN, rtol=1e-3)
    np.testing.assert_allclose(tail.bearing, 90.0, atol=0.01)
    assert tail.headwind(100.0, 500.0) == pytest.approx(-10 * K_OPEN, rel=1e-3)


def test_crosswind_gives_no_headwind():
    w = wind_for(profile(), [10, 10], [0, 0])
    np.testing.assert_allclose(w.headwind_grid, 0.0, atol=0.01)


def test_interpolation_in_time_and_clamping():
    w = wind_for(profile(), [0, 10, 10], [90, 90, 90])
    full = 10 * K_OPEN
    assert w.headwind(0.0, 1000.0) == pytest.approx(0.0, abs=1e-9)
    assert w.headwind(450.0, 1000.0) == pytest.approx(full / 2, rel=1e-3)
    assert w.headwind(-100.0, 1000.0) == pytest.approx(0.0, abs=1e-9)  # before the data
    assert w.headwind(1e6, 5000.0) == pytest.approx(full, rel=1e-3)  # after the data, past the end
    assert w.covers(1800.0) and not w.covers(1801.0)


def test_start_between_steps():
    later = T0.replace(minute=7, second=30)
    w = wind_for(profile(), [0, 10, 10], [90, 90, 90], start=later)
    assert w.headwind(0.0, 0.0) == pytest.approx(10 * K_OPEN / 2, rel=1e-3)


def test_smoothing_spreads_a_step_along_the_route():
    p = profile()
    w_sharp = wind_for(p, [10, 10], [90, 90], smoothing=0.0)
    grid = w_sharp.headwind_grid.copy()
    assert np.allclose(grid, grid[0])  # constant field
    # A constant field does not change with smoothing.
    w_smooth = wind_for(p, [10, 10], [90, 90], smoothing=50.0)
    np.testing.assert_allclose(w_smooth.headwind_grid, grid, rtol=1e-9)


def test_canyon_along_route_gives_headwind_along_street():
    # A street to the east between two rows of 15 m buildings (H/W = 0.75).
    p = profile()
    x, y = Transformer.from_crs("EPSG:4326", UTM, always_xy=True).transform(p.lon, p.lat)
    # Rows parallel to the projected route (a line of constant latitude is
    # not horizontal in UTM), 10 m to 30 m from its centre line.
    line = shapely.LineString(np.column_stack([x, y]))
    rows = [shapely.offset_curve(line, side * 20.0).buffer(10.0, cap_style="flat")
            for side in (1, -1)]
    surf = bl.UrbanSurface(
        crs=UTM, buildings=np.array(rows, dtype=object), heights=np.array([15.0, 15.0]),
        height_source=np.array(["height"] * 2, dtype=object),
        land_cover=np.array([], dtype=object), land_z0=np.array([]),
    )
    # North-east wind: in the street it turns to blow along the street (from
    # the east), so the cyclist riding east gets a headwind.
    w = rw.route_wind(p.lat, p.lon, p.distance, T0, surface=surf,
                      reference=reference([10, 10], [45, 45]))
    mid = len(p.distance) // 2
    assert w.table.in_canyon[mid]
    assert w.headwind_grid[mid, 0] > 0.9 * w.rider_speed[mid, 0]


def test_reference_steps():
    now = datetime(2026, 12, 10, 12, 7, tzinfo=timezone.utc)
    past, forecast = rw.reference_steps(datetime(2026, 12, 10, 11, 0, tzinfo=timezone.utc), 3600, now)
    assert (past, forecast) == (5, 2)
    past, forecast = rw.reference_steps(datetime(2026, 12, 10, 14, 0, tzinfo=timezone.utc), 3600, now)
    assert (past, forecast) == (0, 14)


def test_travel_time_with_wind():
    p = profile(n=401)  # 10 km
    rider = CyclistParameters(mass_cyclist=70.0)
    still = travel_time(p, rider, 200.0).time
    tail = travel_time(p, rider, 200.0, headwind=wind_for(p, [8] * 12, [270] * 12).headwind).time
    head = travel_time(p, rider, 200.0, headwind=wind_for(p, [8] * 12, [90] * 12).headwind).time
    assert tail < still < head


def test_cli_with_wind(monkeypatch, tmp_path, capsys):
    p = profile(n=401)
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: p)
    calls = []

    def fake_route_wind(lat, lon, distance, start, duration):
        calls.append(start)
        return wind_for(p, [8] * 20, [90] * 20, start=T0)

    monkeypatch.setattr(cli, "route_wind", fake_route_wind)
    out = tmp_path / "p.csv"
    code = cli.main(["time", "route.gpx", "--power", "200", "--mass", "70", "--wind",
                     "--start", "2026-12-10T08:00+00:00", "-o", str(out)])
    assert code == 0
    assert calls[0] == T0
    text = capsys.readouterr().out
    assert "Wind:      8.0 m/s from 90 deg at 80 m" in text
    assert "No wind:" in text and "wind delay" in text
    rows = list(csv.DictReader(out.open()))
    assert float(rows[200]["headwind_m_s"]) == pytest.approx(8 * K_OPEN, rel=1e-2)
    assert float(rows[200]["wind_speed_factor_K"]) == pytest.approx(K_OPEN, rel=1e-2)


def test_cli_without_wind_has_no_wind_columns(monkeypatch, tmp_path):
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: profile(n=41))
    out = tmp_path / "p.csv"
    assert cli.main(["time", "r.gpx", "--power", "200", "--mass", "70", "-o", str(out)]) == 0
    assert "headwind_m_s" not in out.read_text().splitlines()[0]


def test_parse_start_local_and_utc():
    assert cli._parse_start("2026-12-10T08:00+01:00") == datetime(2026, 12, 10, 7, 0, tzinfo=timezone.utc)
    assert cli._parse_start("2026-12-10T08:00").tzinfo == timezone.utc


def test_cli_reports_download_errors(monkeypatch, capsys):
    import requests

    def fail(path, buffer):
        raise requests.ConnectionError("refused")

    monkeypatch.setattr(cli, "profile_from_gpx", fail)
    assert cli.main(["time", "r.gpx", "--power", "200", "--mass", "70"]) == 1
    assert "could not download the OpenStreetMap network" in capsys.readouterr().err
