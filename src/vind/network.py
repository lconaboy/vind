"""Download and prepare the OpenStreetMap network that a cyclist can use."""

from __future__ import annotations

import os
from pathlib import Path

import networkx as nx
import numpy as np
import osmnx as ox
from shapely.geometry import LineString, Polygon

from vind import osm_local
from vind.gpx import RoutePoints
from vind.overpass import prepare_osmnx

# The osmnx "bike" network: every way with a highway tag, less ways that are
# not usable by bicycle (footways, motorways, steps, private access, ...).
_BIKE_FILTER = (
    '["highway"]["area"!~"yes"]["access"!~"private"]'
    '["highway"!~"abandoned|bus_guideway|construction|corridor|elevator|'
    "escalator|footway|motor|no|planned|platform|proposed|raceway|razed|"
    'rest_area|services|steps"]'
    '["bicycle"!~"no"]["service"!~"private"]'
)
# Footways where cycling is explicitly allowed (e.g. UK shared-use paths),
# which the osmnx "bike" network leaves out.
_SHARED_FOOTWAY_FILTER = (
    '["highway"="footway"]["area"!~"yes"]["access"!~"private"]'
    '["bicycle"~"^(yes|designated|permissive)$"]'
)
BIKE_FILTERS = [_BIKE_FILTER, _SHARED_FOOTWAY_FILTER]
"""Overpass way filters for the network a cyclist can ride on."""

_EXTRA_WAY_TAGS = ["oneway:bicycle", "cycleway", "bicycle", "surface", "layer"]
_CONTRAFLOW_CYCLEWAY = {"opposite", "opposite_lane", "opposite_track"}


def _default_cache_folder() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(base) / "vind" / "osmnx"


def use_default_cache() -> None:
    """Set up osmnx for vind (:func:`vind.overpass.prepare_osmnx`).

    Puts the osmnx cache in ``~/.cache/vind/osmnx``, unless the caller
    already set the osmnx cache folder, and installs the polite Overpass
    client (retries and bans: see :mod:`vind.overpass`).
    """
    folder = None
    if str(ox.settings.cache_folder) == "./cache":
        folder = str(_default_cache_folder())
    prepare_osmnx(folder)


def tag_values(value: object) -> set[str]:
    """Tag values of an edge; simplified edges can hold a list of values."""
    if value is None:
        return set()
    if isinstance(value, list):
        return {str(v) for v in value}
    return {str(value)}


def add_contraflow_edges(G: nx.MultiDiGraph) -> int:
    """Add reverse edges to one-way streets where cycling both ways is legal.

    osmnx makes a street one-way for every network type except walking. It
    ignores ``oneway:bicycle=no`` and ``cycleway=opposite*``, which allow
    cyclists to ride against the traffic flow. This adds the reverse edge for
    those streets. Returns the number of edges added.
    """
    added = []
    for u, v, data in G.edges(data=True):
        if not data.get("oneway"):
            continue
        contraflow = "no" in tag_values(data.get("oneway:bicycle")) or bool(
            tag_values(data.get("cycleway")) & _CONTRAFLOW_CYCLEWAY
        )
        if not contraflow:
            continue
        osmid = data.get("osmid")
        exists = any(
            d.get("osmid") == osmid for d in G.get_edge_data(v, u, default={}).values()
        )
        if exists:
            continue
        reverse = dict(data)
        reverse["reversed"] = not data.get("reversed", False)
        if "geometry" in data:
            reverse["geometry"] = LineString(data["geometry"].coords[::-1])
        added.append((v, u, reverse))
    for v, u, data in added:
        G.add_edge(v, u, **data)
    return len(added)


def prepare_graph(G: nx.MultiDiGraph) -> nx.MultiDiGraph:
    """Project a lat/lon graph to UTM and give every edge a geometry.

    Every edge of the returned graph has a ``geometry`` (a LineString from
    ``u`` to ``v`` in metres) and a ``proj_length`` equal to its length.
    """
    G = ox.project_graph(G)
    for u, v, data in G.edges(data=True):
        if "geometry" not in data:
            data["geometry"] = LineString(
                [(G.nodes[u]["x"], G.nodes[u]["y"]), (G.nodes[v]["x"], G.nodes[v]["y"])]
            )
        data["proj_length"] = data["geometry"].length
    return G


def route_polygon(points: RoutePoints, buffer: float = 500.0) -> Polygon:
    """Lat/lon polygon that contains the route with ``buffer`` metres around it."""
    line = LineString(np.column_stack([points.lon, points.lat]))
    projected, crs = ox.projection.project_geometry(line)
    area = projected.buffer(buffer)
    polygon, _ = ox.projection.project_geometry(area, crs=crs, to_latlong=True)
    return polygon


def download_network(points: RoutePoints, buffer: float = 500.0) -> nx.MultiDiGraph:
    """Download the cycling network around a route from OpenStreetMap.

    If the environment variable ``OSM_DATA_DIR`` is set, the network is read
    from the local ``.osm.pbf`` file there (:mod:`vind.osm_local`).
    Otherwise it is downloaded from the Overpass API through osmnx. Responses are cached in
    ``~/.cache/vind/osmnx`` (or ``$XDG_CACHE_HOME``) unless the osmnx cache
    folder was set by the caller. Retries follow the rules of the public
    Overpass server (:mod:`vind.overpass`); if the server cannot be reached,
    :class:`vind.overpass.OverpassUnavailableError` is raised at once.
    Returns a projected graph; see :func:`prepare_graph`.
    """
    use_default_cache()
    for tag in _EXTRA_WAY_TAGS:
        if tag not in ox.settings.useful_tags_way:
            ox.settings.useful_tags_way = [*ox.settings.useful_tags_way, tag]

    polygon = route_polygon(points, buffer)
    if osm_local.local_pbf() is not None:
        G = osm_local.graph_from_polygon(
            polygon, BIKE_FILTERS, simplify=False, retain_all=True
        )
    else:
        G = ox.graph_from_polygon(
            polygon, custom_filter=BIKE_FILTERS, simplify=False, retain_all=True
        )
    # Keep bridges and tunnels as separate edges, so that their elevation can
    # be treated apart from the terrain on either side.
    G = ox.simplify_graph(G, edge_attrs_differ=["bridge", "tunnel"])
    add_contraflow_edges(G)
    return prepare_graph(G)
