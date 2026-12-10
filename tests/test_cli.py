import csv

import numpy as np

from vind import cli
from vind.route import RouteProfile


def flat_profile():
    d = np.linspace(0, 10_000, 401)
    return RouteProfile(
        distance=d, lat=np.full_like(d, 51.0), lon=np.linspace(-2, -1.9, len(d)),
        elevation=np.zeros_like(d), gradient=np.zeros_like(d),
        on_structure=np.zeros(len(d), dtype=bool),
    )


def test_time_command(monkeypatch, tmp_path, capsys):
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: flat_profile())
    out = tmp_path / "p.csv"
    code = cli.main(["time", "route.gpx", "--power", "200", "--mass", "70", "-o", str(out)])
    assert code == 0
    text = capsys.readouterr().out
    assert "Distance:  10.00 km" in text
    assert "Time:      0:1" in text  # between 10 and 20 minutes
    rows = list(csv.DictReader(out.open()))
    assert len(rows) == 401
    assert float(rows[-1]["time_s"]) > float(rows[1]["time_s"]) > 0


def test_format_duration():
    assert cli._format_duration(3725.4) == "1:02:05"


def test_city_bike_preset(monkeypatch, capsys):
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: flat_profile())
    assert cli.main(["time", "route.gpx", "--power", "100", "--mass", "70"]) == 0
    road = capsys.readouterr().out
    assert cli.main(["time", "route.gpx", "--power", "100", "--mass", "70", "--bike", "city"]) == 0
    city = capsys.readouterr().out
    assert "Bike:      city bike (Gazelle Classic, Nexus 3 in gear 2), 22 kg" in city
    assert "drag area 0.60 m^2" in city

    def seconds(text):
        h, m, s = text.split("Time:")[1].split()[0].split(":")
        return 3600 * int(h) + 60 * int(m) + int(s)

    assert seconds(city) > 1.2 * seconds(road)


def test_preset_values_can_be_changed(monkeypatch, capsys):
    monkeypatch.setattr(cli, "profile_from_gpx", lambda path, buffer: flat_profile())
    assert cli.main(["time", "r.gpx", "--power", "100", "--mass", "70", "--bike", "city",
                     "--bike-mass", "18"]) == 0
    assert ", 18 kg," in capsys.readouterr().out
