import numpy as np
import pytest

from vind import wind

T0 = 1_796_827_500  # a 15-minute step [unix s]
STEPS = 3


class FakeResponse:
    def __init__(self, payload):
        self.status_code = 200
        self.payload = payload

    def raise_for_status(self):
        pass

    def json(self):
        return self.payload


class FakeOpenMeteo:
    """A model with a regular grid of cells, ``spacing`` degrees apart.

    ``field(lat, lon)`` gives (speed_10m, direction_10m, speed_80m,
    direction_80m, gusts_10m, ground elevation) of the cell at (lat, lon).
    """

    def __init__(self, field, spacing=0.01):
        self.field = field
        self.spacing = spacing
        self.calls = []

    def get(self, url, params, timeout):
        self.calls.append(params)
        lats = [float(v) for v in params["latitude"].split(",")]
        lons = [float(v) for v in params["longitude"].split(",")]
        out = []
        for lat, lon in zip(lats, lons):
            clat = round(lat / self.spacing) * self.spacing
            clon = round(lon / self.spacing) * self.spacing
            s10, d10, s80, d80, g10, ele = self.field(clat, clon)
            out.append({
                "latitude": clat,
                "longitude": clon,
                "elevation": ele,
                "timezone": "Europe/Copenhagen",
                "minutely_15": {
                    "time": [T0 + 900 * i for i in range(STEPS)],
                    "wind_speed_10m": [s10] * STEPS,
                    "wind_direction_10m": [d10] * STEPS,
                    "wind_speed_80m": [s80] * STEPS,
                    "wind_direction_80m": [d80] * STEPS,
                    "wind_gusts_10m": [g10] * STEPS,
                },
            })
        return FakeResponse(out if len(out) > 1 else out[0])


def get(session, lat=55.6615555, lon=12.6075816, **kwargs):
    return wind.open_meteo_wind(
        lat, lon, session=session, past_minutely_15=1, forecast_minutely_15=2, **kwargs
    )


def test_linear_field_is_reproduced():
    # Speed linear in latitude and longitude, uniform profile.
    def field(lat, lon):
        s = 5 + 100 * (lat - 55.66) + 50 * (lon - 12.60)
        return s, 270, s, 270, 2 * s, 0.0

    s = FakeOpenMeteo(field)
    r = get(s)
    expected = 5 + 100 * (55.6615555 - 55.66) + 50 * (12.6075816 - 12.60)
    np.testing.assert_allclose(r.speed, expected, rtol=1e-4)
    np.testing.assert_allclose(r.gusts, 2 * expected, rtol=1e-4)
    np.testing.assert_allclose(r.direction, 270)
    assert r.time[0] == np.datetime64(T0, "s")
    assert len(r.time) == STEPS
    assert r.timezone == "Europe/Copenhagen"
    # One request for all the stencil points.
    assert len(s.calls) == 1
    assert len(s.calls[0]["latitude"].split(",")) == 25
    assert s.calls[0]["elevation"] == ",".join(["nan"] * 25)


def test_target_above_cell_ground_uses_wind_higher_up():
    # Flat cells at 0 m. Profile exponent ln(2) / ln(8) = 1/3, so the speed at
    # 80 m is twice the speed at 10 m.
    s = FakeOpenMeteo(lambda lat, lon: (5.0, 180.0, 10.0, 200.0, 8.0, 0.0))
    r = get(s, elevation=70.0, height=10.0)  # 80 m above the cell ground
    np.testing.assert_allclose(r.speed, 10.0)
    np.testing.assert_allclose(r.gusts, 16.0)
    np.testing.assert_allclose(r.direction, 200.0)


def test_no_elevation_means_height_above_cell_ground():
    s = FakeOpenMeteo(lambda lat, lon: (5.0, 180.0, 10.0, 200.0, 8.0, 300.0))
    r = get(s, height=10.0)
    np.testing.assert_allclose(r.speed, 5.0)
    np.testing.assert_allclose(r.direction, 180.0)


def test_target_below_cell_ground_is_clipped_to_min_height():
    s = FakeOpenMeteo(lambda lat, lon: (5.0, 180.0, 10.0, 200.0, 8.0, 100.0))
    r = get(s, elevation=0.0, height=10.0)
    np.testing.assert_allclose(r.speed, 5.0 * (wind.MIN_HEIGHT / 10.0) ** (1 / 3))


def test_coarse_model_uses_single_cell():
    # Every stencil point falls in one cell.
    s = FakeOpenMeteo(lambda lat, lon: (4.0, 90.0, 4.0, 90.0, 6.0, 0.0), spacing=1.0)
    r = get(s)
    np.testing.assert_allclose(r.speed, 4.0)


def test_single_location_response():
    s = FakeOpenMeteo(lambda lat, lon: (4.0, 90.0, 4.0, 90.0, 6.0, 12.0))
    time, tz, cells = wind.fetch_wind_cells(
        [55.0], [12.0], past_minutely_15=0, forecast_minutely_15=3, session=s
    )
    assert len(cells) == 1 and cells[0].elevation == 12.0
    assert len(time) == STEPS


def test_missing_values_become_nan():
    s = FakeOpenMeteo(lambda lat, lon: (None, None, None, None, None, 0.0))
    r = get(s)
    assert np.all(np.isnan(r.speed)) and np.all(np.isnan(r.gusts))


@pytest.mark.parametrize("past, forecast", [(-1, 4), (0, 0)])
def test_invalid_steps(past, forecast):
    with pytest.raises(ValueError):
        wind.fetch_wind_cells(
            [55.0], [12.0], past_minutely_15=past, forecast_minutely_15=forecast,
            session=FakeOpenMeteo(lambda lat, lon: None),
        )


def test_blend_directions_wraps_north():
    d = wind.blend_directions(np.array([[350.0], [10.0]]), np.array([[1.0], [1.0]]))
    np.testing.assert_allclose(d, 0.0, atol=1e-9)


def test_shear_exponent():
    a = wind.shear_exponent(np.array([5.0, 0.0, 5.0, 5.0]), np.array([10.0, 3.0, 4.0, 1e6]))
    np.testing.assert_allclose(
        a, [1 / 3, wind.DEFAULT_SHEAR_EXPONENT, 0.0, wind.MAX_SHEAR_EXPONENT]
    )


def test_interpolation_weights_inside_triangle():
    w = wind.interpolation_weights(
        0.25, 0.25, np.array([0.0, 1.0, 0.0, 5.0]), np.array([0.0, 0.0, 1.0, 5.0])
    )
    assert w.sum() == pytest.approx(1.0)
    assert np.all(w >= 0) and w[3] == 0.0


def test_reference_wind_uses_80m_values():
    s = FakeOpenMeteo(lambda lat, lon: (5.0, 180.0, 9.0, 200.0, 8.0, 50.0))
    r = wind.open_meteo_reference_wind(
        55.6615555, 12.6075816, session=s, past_minutely_15=1, forecast_minutely_15=2
    )
    np.testing.assert_allclose(r.speed, 9.0)
    np.testing.assert_allclose(r.direction, 200.0)
    np.testing.assert_allclose(r.gusts, 8.0)  # 10 m gusts
    assert r.height == 80.0 and r.elevation is None
