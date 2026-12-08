"""Offline fixtures: a small projected street network and GPX helpers."""

from __future__ import annotations

import networkx as nx
import numpy as np
import pytest
from pyproj import Transformer
from shapely.geometry import LineString

from vind.gpx import RoutePoints

CRS = "EPSG:32630"  # UTM zone 30N (south-west England)
X0, Y0 = 500_000.0, 5_700_000.0
SPACING = 100.0
N = 5

_to_latlon = Transformer.from_crs(CRS, "EPSG:4326", always_xy=True)


def node_id(i: int, j: int) -> int:
    """Node at column i (east), row j (north) of the grid."""
    return i * 10 + j


def xy(node: int) -> tuple[float, float]:
    return X0 + (node // 10) * SPACING, Y0 + (node % 10) * SPACING


def add_edge(G: nx.MultiDiGraph, u: int, v: int, both: bool = True, **attrs) -> None:
    line = LineString([(G.nodes[n]["x"], G.nodes[n]["y"]) for n in (u, v)])
    for a, b, geom in [(u, v, line), (v, u, LineString(line.coords[::-1]))][: 2 if both else 1]:
        G.add_edge(a, b, geometry=geom, proj_length=geom.length, **attrs)


def make_grid() -> nx.MultiDiGraph:
    """5 x 5 grid of two-way streets, 100 m apart, in a projected CRS."""
    G = nx.MultiDiGraph(crs=CRS)
    for i in range(N):
        for j in range(N):
            x, y = xy(node_id(i, j))
            G.add_node(node_id(i, j), x=x, y=y)
    for i in range(N):
        for j in range(N):
            if i + 1 < N:
                add_edge(G, node_id(i, j), node_id(i + 1, j), highway="residential")
            if j + 1 < N:
                add_edge(G, node_id(i, j), node_id(i, j + 1), highway="residential")
    return G


def to_points(x: np.ndarray, y: np.ndarray) -> RoutePoints:
    lon, lat = _to_latlon.transform(x, y)
    return RoutePoints(lat=np.asarray(lat), lon=np.asarray(lon))


def along(nodes: list[int], step: float) -> tuple[np.ndarray, np.ndarray]:
    """Points every ``step`` metres along straight lines through ``nodes``."""
    line = LineString([xy(n) for n in nodes])
    d = np.append(np.arange(0, line.length, step), line.length)
    pts = [line.interpolate(s) for s in d]
    return np.array([p.x for p in pts]), np.array([p.y for p in pts])


@pytest.fixture
def grid() -> nx.MultiDiGraph:
    return make_grid()
