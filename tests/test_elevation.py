import numpy as np
import pytest

from vind import elevation as el


class FakeResponse:
    def __init__(self, status, payload=None):
        self.status_code = status
        self.payload = payload

    def raise_for_status(self):
        if self.status_code >= 400:
            raise RuntimeError(f"HTTP {self.status_code}")

    def json(self):
        return self.payload


class FakeSession:
    def __init__(self, statuses=()):
        self.calls = []
        self.statuses = list(statuses)

    def get(self, url, params, timeout):
        self.calls.append(params)
        if self.statuses:
            return FakeResponse(self.statuses.pop(0))
        lats = [float(v) for v in params["latitude"].split(",")]
        return FakeResponse(200, {"elevation": [10 * v for v in lats]})


def test_batches_of_100():
    s = FakeSession()
    lat = np.linspace(50, 51, 250)
    out = el.open_meteo_elevation(lat, np.zeros(250), session=s)
    assert [len(c["latitude"].split(",")) for c in s.calls] == [100, 100, 50]
    np.testing.assert_allclose(out, 10 * lat, atol=1e-3)


def test_retries_on_rate_limit(monkeypatch):
    monkeypatch.setattr(el.time, "sleep", lambda s: None)
    s = FakeSession(statuses=[429, 503])
    out = el.open_meteo_elevation([51.0], [0.0], session=s)
    assert len(s.calls) == 3
    assert out[0] == pytest.approx(510)


def test_gives_up_after_retries(monkeypatch):
    monkeypatch.setattr(el.time, "sleep", lambda s: None)
    s = FakeSession(statuses=[429] * 5)
    with pytest.raises(RuntimeError, match="429"):
        el.open_meteo_elevation([51.0], [0.0], session=s, retries=2)
