import numpy as np
import pytest
from conftest import X0, Y0, along, node_id, to_points, xy

from vind.matching import MatchingError, MatchingOptions, _thin, match_route


def node_path(route) -> list[int]:
    """Nodes passed through, from the start of the first edge."""
    nodes = [route.traversals[0].u]
    for t in route.traversals:
        nodes.append(t.v)
    return nodes


def noisy(x, y, sigma, seed, corr=0.9):
    """Add GPS-like noise: slowly varying (AR(1)) plus a little jitter."""
    rng = np.random.default_rng(seed)

    def ar(n):
        e = np.empty(n)
        e[0] = rng.normal(0, sigma)
        for i in range(1, n):
            e[i] = corr * e[i - 1] + rng.normal(0, sigma * np.sqrt(1 - corr**2))
        return e + rng.normal(0, 1.0, n)

    return x + ar(len(x)), y + ar(len(y))


PATH = [node_id(0, 0), node_id(1, 0), node_id(2, 0), node_id(2, 1),
        node_id(2, 2), node_id(3, 2), node_id(4, 2)]


@pytest.mark.parametrize("seed", range(5))
def test_dense_noisy_track(grid, seed):
    x, y = along(PATH, step=5.0)
    x, y = noisy(x, y, sigma=6.0, seed=seed)
    route = match_route(grid, to_points(x, y))
    # Noise at the ends can add a stub of a few metres on a further edge.
    main = [(t.u, t.v) for t in route.traversals if t.length > 25]
    assert main == list(zip(PATH, PATH[1:], strict=False))
    assert route.length == pytest.approx(600.0, abs=20.0)


def test_sparse_waypoints_give_shortest_path(grid):
    nodes = [node_id(0, 0), node_id(4, 0), node_id(4, 4)]
    x = np.array([xy(n)[0] for n in nodes])
    y = np.array([xy(n)[1] for n in nodes])
    route = match_route(grid, to_points(x, y))
    assert route.length == pytest.approx(800.0, abs=1.0)
    assert node_path(route)[-1] == node_id(4, 4)
    for t in route.traversals[:4]:
        assert t.u // 10 < t.v // 10  # first four edges go east


def test_dead_end_spur_is_not_taken(grid):
    # 15 m dead end to the south of (2, 0), close to the track.
    from conftest import add_edge

    grid.add_node(99, x=X0 + 200, y=Y0 - 15)
    add_edge(grid, node_id(2, 0), 99, highway="service")
    nodes = [node_id(0, 0), node_id(4, 0)]
    for seed in range(5):
        x, y = along(nodes, step=5.0)
        x, y = noisy(x, y, sigma=6.0, seed=seed, corr=0.0)
        route = match_route(grid, to_points(x, y))
        assert 99 not in node_path(route)
        assert route.length == pytest.approx(400.0, abs=20.0)


def test_u_turn_part_way_along_an_edge(grid):
    x1, y1 = np.arange(0, 251, 5.0) + X0, np.full(51, Y0)
    x = np.concatenate([x1, x1[::-1][1:]])
    y = np.concatenate([y1, y1[1:]])
    route = match_route(grid, to_points(x, y))
    assert route.length == pytest.approx(500.0, abs=10.0)
    # The edge between (2, 0) and (3, 0) is used only in part, both ways.
    partial = [t for t in route.traversals if {t.u, t.v} == {node_id(2, 0), node_id(3, 0)}]
    assert len(partial) == 2
    assert all(t.length < 60 for t in partial)


def test_one_way_street_is_respected(grid):
    # Only eastbound allowed between (1, 0) and (2, 0).
    grid.remove_edge(node_id(2, 0), node_id(1, 0))
    x, y = along([node_id(4, 0), node_id(0, 0)], step=5.0)
    route = match_route(grid, to_points(x, y))
    used = {(t.u, t.v) for t in route.traversals}
    assert (node_id(2, 0), node_id(1, 0)) not in used
    assert route.length > 500.0  # a detour around the block


def test_disconnected_network_raises(grid):
    for j in range(5):
        a, b = node_id(2, j), node_id(3, j)
        grid.remove_edge(a, b)
        grid.remove_edge(b, a)
    x, y = along([node_id(0, 0), node_id(4, 0)], step=5.0)
    with pytest.raises(MatchingError, match="no path"):
        match_route(grid, to_points(x, y), MatchingOptions(max_skipped=1))


def test_points_far_from_network_raise(grid):
    x = np.array([X0 - 5000, X0 - 4000])
    y = np.array([Y0, Y0])
    with pytest.raises(MatchingError, match="near the network"):
        match_route(grid, to_points(x, y))


def test_thin_is_not_biased_to_outliers():
    x = np.arange(0, 300, 5.0)
    y = np.zeros_like(x)
    y[7] = 40.0  # a single outlier
    keep = _thin(x, y, spacing=30.0)
    assert keep[0] == 0 and keep[-1] == len(x) - 1
    gaps = np.diff(x[keep])
    assert gaps.min() >= 15 and gaps.max() <= 45


def test_geometry_is_continuous(grid):
    x, y = along(PATH, step=5.0)
    route = match_route(grid, to_points(x, y))
    line = route.geometry()
    assert line.length == pytest.approx(route.length)
    assert line.length == pytest.approx(600.0, abs=1.0)
