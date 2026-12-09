from datetime import datetime, timezone

import numpy as np

from vind import dmi


class FakeResponse:
    status_code = 200

    def __init__(self, payload):
        self.payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self.payload


def feature(observed, value):
    return {"properties": {"observed": observed, "value": value, "parameterId": "wind_speed"}}


class FakeDMI:
    """Two pages of results, newest first, with one duplicate."""

    def __init__(self):
        self.calls = []

    def get(self, url, params, timeout):
        self.calls.append((url, params))
        if len(self.calls) == 1:
            return FakeResponse({
                "features": [feature("2026-12-08T01:10:00Z", 4.0), feature("2026-12-08T01:00:00Z", 3.0)],
                "links": [{"rel": "next", "href": "https://example.org/next"}],
            })
        if len(self.calls) == 2:
            return FakeResponse({
                "features": [feature("2026-12-08T01:00:00Z", 3.0), feature("2026-12-08T00:50:00Z", 2.0)],
                "links": [],
            })
        raise AssertionError("too many requests")


def test_observations_follow_pages_and_sort():
    s = FakeDMI()
    t, v = dmi.dmi_observations(
        "06180", "wind_speed",
        datetime(2026, 12, 8, tzinfo=timezone.utc), datetime(2026, 12, 9, tzinfo=timezone.utc),
        session=s,
    )
    assert s.calls[0][1]["stationId"] == "06180"
    assert s.calls[0][1]["datetime"] == "2026-12-08T00:00:00Z/2026-12-09T00:00:00Z"
    assert s.calls[1] == ("https://example.org/next", {})
    np.testing.assert_array_equal(
        t, np.array(["2026-12-08T00:50", "2026-12-08T01:00", "2026-12-08T01:10"], dtype="datetime64[s]")
    )
    np.testing.assert_allclose(v, [2.0, 3.0, 4.0])


def test_hourly_means():
    t = np.array(["2026-12-08T00:10", "2026-12-08T00:50", "2026-12-08T01:00", "2026-12-08T01:30"],
                 dtype="datetime64[s]")
    hours, means = dmi.hourly_means(t, np.array([1.0, 3.0, 5.0, np.nan]))
    np.testing.assert_array_equal(hours, np.array(["2026-12-08T00", "2026-12-08T01"], dtype="datetime64[s]"))
    np.testing.assert_allclose(means, [2.0, 5.0])


def test_hourly_mean_direction_wraps_north():
    t = np.array(["2026-12-08T00:10", "2026-12-08T00:20"], dtype="datetime64[s]")
    _, d = dmi.hourly_mean_direction(t, np.array([350.0, 10.0]))
    assert min(d[0], 360 - d[0]) < 1e-9
