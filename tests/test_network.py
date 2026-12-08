import networkx as nx
import numpy as np
import pytest
from shapely.geometry import LineString

from vind.gpx import RoutePoints
from vind.network import add_contraflow_edges, prepare_graph, route_polygon, tag_values


def latlon_graph():
    G = nx.MultiDiGraph(crs="EPSG:4326")
    G.add_node(1, x=-2.36, y=51.38)
    G.add_node(2, x=-2.35, y=51.38)
    G.add_node(3, x=-2.35, y=51.39)
    G.add_node(4, x=-2.36, y=51.39)
    bend = LineString([(-2.36, 51.38), (-2.355, 51.381), (-2.35, 51.38)])
    G.add_edge(1, 2, osmid=10, oneway=True, **{"oneway:bicycle": "no"}, geometry=bend)
    G.add_edge(2, 3, osmid=11, oneway=True)
    G.add_edge(3, 4, osmid=12, oneway=True, cycleway=["no", "opposite_lane"])
    G.add_edge(4, 1, osmid=13, oneway=False)
    G.add_edge(1, 4, osmid=13, oneway=False)
    G.add_edge(4, 3, osmid=12, oneway=True, **{"oneway:bicycle": "no"})  # reverse exists
    return G


def test_tag_values():
    assert tag_values(None) == set()
    assert tag_values("yes") == {"yes"}
    assert tag_values(["yes", "no"]) == {"yes", "no"}


def test_contraflow_edges():
    G = latlon_graph()
    assert add_contraflow_edges(G) == 1
    assert G.has_edge(2, 1)
    assert not G.has_edge(3, 2)  # plain one-way street
    assert len(G.get_edge_data(3, 4)) == 1 and len(G.get_edge_data(4, 3)) == 1
    reverse = next(iter(G.get_edge_data(2, 1).values()))
    assert list(reverse["geometry"].coords) == list(G.edges[1, 2, 0]["geometry"].coords)[::-1]


def test_prepare_graph_projects_and_adds_geometry():
    G = prepare_graph(latlon_graph())
    assert "UTM" in str(G.graph["crs"]) or "326" in str(G.graph["crs"])
    for u, v, d in G.edges(data=True):
        geom = d["geometry"]
        assert d["proj_length"] == pytest.approx(geom.length)
        assert geom.coords[0] == pytest.approx((G.nodes[u]["x"], G.nodes[u]["y"]))
        assert geom.coords[-1] == pytest.approx((G.nodes[v]["x"], G.nodes[v]["y"]))
    # 0.01 degrees of latitude is about 1112 m.
    assert G.edges[2, 3, 0]["proj_length"] == pytest.approx(1112, rel=0.01)


def test_route_polygon_contains_route_with_buffer():
    pts = RoutePoints(np.array([51.38, 51.39]), np.array([-2.36, -2.35]))
    poly = route_polygon(pts, buffer=500)
    from shapely.geometry import Point

    assert poly.contains(Point(-2.36, 51.38))
    assert poly.contains(Point(-2.36 - 0.006, 51.38))  # ~420 m west
    assert not poly.contains(Point(-2.36 - 0.01, 51.38))  # ~700 m west
