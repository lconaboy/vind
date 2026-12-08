import numpy as np
import pytest
from conftest import CRS, X0, Y0, along, node_id, to_points
from pyproj import Transformer

from vind.matching import match_route
from vind.power import CyclistParameters, simulate, steady_state_speed
from vind.route import build_profile, travel_time

_to_xy = Transformer.from_crs("EPSG:4326", CRS, always_xy=True)
RIDER = CyclistParameters(mass_cyclist=70.0)


def match(grid, nodes):
    x, y = along(nodes, step=10.0)
    return match_route(grid, to_points(x, y))


def test_constant_slope(grid):
    def slope(lat, lon):  # 5 % uphill to the north
        _, y = _to_xy.transform(lon, lat)
        return 0.05 * (np.asarray(y) - Y0)

    route = match(grid, [node_id(1, 0), node_id(1, 4)])
    prof = build_profile(route, spacing=10, smoothing=20, elevation=slope)
    assert prof.length == pytest.approx(400, abs=1)
    interior = (prof.distance > 100) & (prof.distance < 300)
    np.testing.assert_allclose(prof.gradient[interior], 0.05, atol=1e-3)
    assert prof.elevation_gain == pytest.approx(20, abs=2)
    assert prof.elevation_loss == pytest.approx(0, abs=1e-9)


def test_bridge_elevation_is_interpolated(grid):
    grid.edges[node_id(2, 0), node_id(3, 0), 0]["bridge"] = "yes"
    queried = []

    def valley(lat, lon):  # 50 m, with a 40 m deep valley under the bridge
        x, _ = _to_xy.transform(lon, lat)
        x = np.asarray(x) - X0
        queried.append(x)
        return np.where((x > 200) & (x < 300), 10.0, 50.0)

    route = match(grid, [node_id(0, 0), node_id(4, 0)])
    prof = build_profile(route, spacing=10, smoothing=20, elevation=valley)
    on_bridge = (prof.distance > 200) & (prof.distance < 300)
    assert prof.on_structure[on_bridge].all()
    assert not prof.on_structure[prof.distance < 195].any()
    np.testing.assert_allclose(prof.elevation, 50.0)
    assert len(queried) == 1  # one call, for the ground points only
    assert not ((queried[0] > 205) & (queried[0] < 295)).any()


def test_travel_time_flat(grid):
    route = match(grid, [node_id(0, 0), node_id(4, 0), node_id(4, 4)])
    prof = build_profile(route, elevation=lambda lat, lon: np.zeros(len(lat)))
    result = travel_time(prof, RIDER, 200.0)
    v = steady_state_speed(RIDER, 200.0)
    # Longer than at constant speed, because the rider starts at 1 m/s.
    assert result.time > prof.length / v
    flat = simulate(RIDER, 200.0, initial_speed=1.0, distance_end=prof.length)
    assert result.time == pytest.approx(flat.finish_time, rel=1e-4)
    assert result.simulation.distance[-1] == pytest.approx(prof.length)


def test_max_speed_on_descent(grid):
    def downhill(lat, lon):  # 8 % down to the north
        _, y = _to_xy.transform(lon, lat)
        return -0.08 * (np.asarray(y) - Y0)

    route = match(grid, [node_id(0, 0), node_id(0, 4)])
    prof = build_profile(route, elevation=downhill)
    free = travel_time(prof, RIDER, 200.0)
    capped = travel_time(prof, RIDER, 200.0, max_speed=8.0)
    assert free.simulation.speed.max() > 10.0
    assert capped.simulation.speed.max() <= 8.0 + 1e-6
    assert capped.time > free.time
