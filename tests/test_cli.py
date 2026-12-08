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
