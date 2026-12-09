import pytest
import numpy as np
from pathlib import Path

from vind.gpx import read_gpx

HEAD = '<?xml version="1.0"?><gpx version="1.1" creator="test" xmlns="http://www.topografix.com/GPX/1/1">'
DATA_PATH = Path(__file__).parent.resolve()
CRAWL_GPX = Path(DATA_PATH, "data", "crawl.gpx")


def write(tmp_path, body):
    p = tmp_path / "r.gpx"
    p.write_text(HEAD + body + "</gpx>", encoding="utf-8")
    return p


def test_track_segments_are_joined(tmp_path):
    p = write(tmp_path, """
      <trk><trkseg>
        <trkpt lat="51.0" lon="-2.0"><ele>10</ele></trkpt>
        <trkpt lat="51.1" lon="-2.1"><ele>20</ele></trkpt>
      </trkseg><trkseg>
        <trkpt lat="51.2" lon="-2.2"><ele>30</ele></trkpt>
      </trkseg></trk>
      <wpt lat="0" lon="0"/>""")
    r = read_gpx(p)
    np.testing.assert_allclose(r.lat, [51.0, 51.1, 51.2])
    np.testing.assert_allclose(r.lon, [-2.0, -2.1, -2.2])
    np.testing.assert_allclose(r.elevation, [10, 20, 30])


def test_route_points_when_no_track(tmp_path):
    p = write(tmp_path, """
      <rte><rtept lat="51.0" lon="-2.0"/><rtept lat="51.5" lon="-2.5"><ele>5</ele></rtept></rte>""")
    r = read_gpx(p)
    assert len(r) == 2
    assert r.elevation is None  # not every point has an elevation


def test_waypoints_as_last_resort(tmp_path):
    p = write(tmp_path, '<wpt lat="51.0" lon="-2.0"/><wpt lat="51.1" lon="-2.0"/>')
    assert len(read_gpx(p)) == 2


def test_too_few_points(tmp_path):
    p = write(tmp_path, '<wpt lat="51.0" lon="-2.0"/>')
    with pytest.raises(ValueError, match="fewer than two"):
        read_gpx(p)


def test_real_route():
    print
    r = read_gpx(CRAWL_GPX)
    assert len(r) == 346

    np.testing.assert_allclose([r.lat[0], r.lat[-1]],
                               [55.6615555, 55.6876675],
                               atol=1e-3)

    np.testing.assert_allclose([r.lon[0], r.lon[-1]],
                               [12.6075816, 12.5596885],
                               atol=1e-3)
