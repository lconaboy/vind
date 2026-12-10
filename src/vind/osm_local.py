"""OpenStreetMap data from a local ``.osm.pbf`` file, read with pyrosm.

If the environment variable ``OSM_DATA_DIR`` is set, vind reads the OSM
data (street network, buildings, land cover) from the newest ``*.osm.pbf``
file in that directory, in preference to the Overpass API. A regional
extract (for example ``denmark-latest.osm.pbf`` from Geofabrik) is
sufficient; the area of the route must be in the extract.

Steps:

1. **Crop.** The area (its bounding box, rounded outward to
   ``TILE_DEGREES``) is cropped from the extract with
   :meth:`pyrosm.OSM.to_pbf`, which streams the file with bounded memory.
   The cropped file is kept in ``~/.cache/vind/osm`` (or
   ``$XDG_CACHE_HOME/vind/osm``), so the next read of the same area does
   not read the large extract again.
2. **Street network.** The ways with a ``highway`` tag are read with pyrosm
   and selected with the same Overpass filters as the online download
   (:data:`vind.network.BIKE_FILTERS`, evaluated by
   :func:`matches_filter`). They are converted to the JSON format of the
   Overpass API and given to the graph builder of osmnx, with the same
   steps as :func:`osmnx.graph_from_polygon`. Thus the graph (one-way
   streets, node ids, tags) is the same as from the online download.
3. **Buildings and land cover.** Read with pyrosm as GeoDataFrames (lat/lon,
   one column for each tag), and limited to the features that intersect
   the area, as :func:`osmnx.features_from_polygon` does.
"""

from __future__ import annotations

import functools
import json
import math
import os
import re
from collections.abc import Iterable
from pathlib import Path
from typing import Any

import geopandas as gpd
import networkx as nx
import osmnx as ox
import pandas as pd
from shapely.geometry.base import BaseGeometry

ENV_VAR = "OSM_DATA_DIR"
TILE_DEGREES = 0.05
"""Crops are rounded outward to this grid [degrees], so that near areas
(for example the network and the buildings of one route) share one crop."""
_NOT_TAGS = {"id", "nodes", "tags", "osm_type", "geometry", "visible",
             "version", "timestamp", "changeset", "uid", "user", "lon", "lat"}


class LocalDataError(RuntimeError):
    """``OSM_DATA_DIR`` is set, but the data cannot be used."""


def local_pbf() -> Path | None:
    """The ``.osm.pbf`` file to use, or None if ``OSM_DATA_DIR`` is not set.

    The newest ``*.osm.pbf`` file in the directory is used.
    """
    folder = os.environ.get(ENV_VAR)
    if not folder:
        return None
    path = Path(folder).expanduser()
    files = sorted(path.glob("*.osm.pbf"), key=lambda p: p.stat().st_mtime) if path.is_dir() else []
    if not files:
        raise LocalDataError(f"{ENV_VAR}={folder} contains no *.osm.pbf file")
    return files[-1]


def _cache_folder() -> Path:
    base = os.environ.get("XDG_CACHE_HOME") or Path.home() / ".cache"
    return Path(base) / "vind" / "osm"


def tile_bounds(polygon: BaseGeometry, tile: float = TILE_DEGREES) -> tuple[float, float, float, float]:
    """Bounds of ``polygon`` (lon/lat), rounded outward to ``tile`` degrees."""
    minx, miny, maxx, maxy = polygon.bounds

    def down(v: float) -> float:
        return round(math.floor(v / tile + 1e-9) * tile, 6)

    def up(v: float) -> float:
        return round(math.ceil(v / tile - 1e-9) * tile, 6)

    return down(minx), down(miny), up(maxx), up(maxy)


def crop(polygon: BaseGeometry, source: Path | None = None) -> Path:
    """Cropped ``.osm.pbf`` that contains ``polygon`` (lon/lat), from the cache
    or made with pyrosm."""
    import pyrosm

    source = source or local_pbf()
    if source is None:
        raise LocalDataError(f"{ENV_VAR} is not set")
    bounds = tile_bounds(polygon)
    stat = source.stat()
    name = (f"{source.name.removesuffix('.osm.pbf')}_{int(stat.st_mtime)}_"
            + "_".join(f"{v:.2f}" for v in bounds) + ".osm.pbf")
    path = _cache_folder() / name
    if path.exists():
        return path
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    pyrosm.OSM(str(source), bounding_box=list(bounds), progress=False).to_pbf(str(tmp))
    tmp.replace(path)
    return path


# --- Overpass filters ------------------------------------------------------------

_CONDITION = re.compile(r'\[\s*"([^"]+)"\s*(?:(!=|!~|=|~)\s*"([^"]*)")?\s*\]')


def parse_filter(text: str) -> list[tuple[str, str | None, str | None]]:
    """Parse an Overpass QL tag filter such as ``["highway"]["access"!~"private"]``.

    Returns (key, operator, value) for each condition. The operator is None
    (the key exists), ``=``, ``!=``, ``~`` or ``!~``.
    """
    conditions = [(m.group(1), m.group(2), m.group(3)) for m in _CONDITION.finditer(text)]
    rest = _CONDITION.sub("", text).strip()
    if rest:
        raise ValueError(f"cannot parse the Overpass filter part {rest!r}")
    return conditions


def matches_filter(tags: dict[str, str], conditions: list[tuple[str, str | None, str | None]]) -> bool:
    """True if ``tags`` satisfy all the conditions, as in Overpass QL.

    ``["k"~"re"]`` needs the key and a value that contains a match of the
    regular expression; ``["k"!~"re"]`` and ``["k"!="v"]`` are also true if
    the key is missing.
    """
    for key, op, value in conditions:
        v = tags.get(key)
        if op is None:
            ok = v is not None
        elif op == "=":
            ok = v == value
        elif op == "!=":
            ok = v != value
        elif op == "~":
            ok = v is not None and re.search(value, v) is not None
        else:  # "!~"
            ok = v is None or re.search(value, v) is None
        if not ok:
            return False
    return True


# --- Reading ---------------------------------------------------------------------


def row_tags(row: pd.Series, tag_columns: Iterable[str]) -> dict[str, str]:
    """All OSM tags of a pyrosm row: the tag columns and the JSON ``tags``."""
    tags: dict[str, str] = {}
    extra = row.get("tags")
    if isinstance(extra, str) and extra:
        try:
            tags.update({k: str(v) for k, v in json.loads(extra).items() if k not in _NOT_TAGS})
        except ValueError:
            pass
    elif isinstance(extra, dict):
        tags.update({k: str(v) for k, v in extra.items() if k not in _NOT_TAGS})
    for col in tag_columns:
        v = row.get(col)
        if v is not None and not (isinstance(v, float) and math.isnan(v)):
            tags[col] = str(v)
    return tags


@functools.lru_cache(maxsize=4)
def _highway_ways(path: str) -> gpd.GeoDataFrame:
    import pyrosm

    osm = pyrosm.OSM(path, keep_node_info=True, keep_metadata=False, progress=False)
    ways = osm.get_data_by_custom_criteria(
        custom_filter={"highway": True}, filter_type="keep",
        keep_nodes=False, keep_relations=False,
    )
    return ways if ways is not None else gpd.GeoDataFrame()


def overpass_elements(
    ways: gpd.GeoDataFrame, filters: list[str], area: BaseGeometry | None = None
) -> list[dict[str, Any]]:
    """Ways that match any of the Overpass ``filters``, and their nodes, in the
    JSON format of the Overpass API (``elements``).

    The node coordinates come from the way geometries (one coordinate for
    each node id). With ``area``, only ways that intersect it are kept.
    """
    parsed = [parse_filter(f) for f in filters]
    if len(ways) == 0:
        return []
    if area is not None:
        ways = ways[ways.intersects(area)]
    tag_columns = [c for c in ways.columns if c not in _NOT_TAGS]
    nodes: dict[int, tuple[float, float]] = {}
    out: list[dict[str, Any]] = []
    for _, row in ways.iterrows():
        tags = row_tags(row, tag_columns)
        if not any(matches_filter(tags, p) for p in parsed):
            continue
        ids = [int(n) for n in row["nodes"]]
        geom = row.geometry
        coords = list(geom.exterior.coords if geom.geom_type == "Polygon" else geom.coords)
        if len(coords) != len(ids):
            continue  # cannot pair nodes and coordinates
        for nid, (lon, lat) in zip(ids, coords, strict=True):
            nodes[nid] = (lat, lon)
        out.append({"type": "way", "id": int(row["id"]), "nodes": ids, "tags": tags})
    out = [{"type": "node", "id": nid, "lat": lat, "lon": lon} for nid, (lat, lon) in nodes.items()] + out
    return out


def graph_from_polygon(
    polygon: BaseGeometry,
    custom_filter: list[str],
    *,
    simplify: bool = True,
    retain_all: bool = False,
    bidirectional: bool = False,
) -> nx.MultiDiGraph:
    """The street network in ``polygon`` from the local data, as
    :func:`osmnx.graph_from_polygon` gives it from Overpass.

    The same steps as osmnx 2: data in the polygon plus 500 m, graph,
    truncation to the buffered polygon, (largest component), (simplification),
    truncation to the polygon, (largest component), street counts.
    """
    poly_proj, crs_utm = ox.projection.project_geometry(polygon)
    poly_buff, _ = ox.projection.project_geometry(poly_proj.buffer(500), crs=crs_utm, to_latlong=True)
    ways = _highway_ways(str(crop(poly_buff)))
    elements = overpass_elements(ways, custom_filter, area=poly_buff)
    if not elements:
        raise ox._errors.InsufficientResponseError("no matching ways in the local OSM data")
    G_buff = ox.graph._create_graph([{"elements": elements}], bidirectional)
    G_buff = ox.truncate.truncate_graph_polygon(G_buff, poly_buff)
    if not retain_all:
        G_buff = ox.truncate.largest_component(G_buff, strongly=False)
    if simplify:
        G_buff = ox.simplification.simplify_graph(G_buff)
    G = ox.truncate.truncate_graph_polygon(G_buff, polygon)
    if not retain_all:
        G = ox.truncate.largest_component(G, strongly=False)
    spn = ox.stats.count_streets_per_node(G_buff, nodes=G.nodes)
    nx.set_node_attributes(G, values=spn, name="street_count")
    return G


@functools.lru_cache(maxsize=8)
def _features(path: str, filter_json: str) -> gpd.GeoDataFrame:
    import pyrosm

    custom = json.loads(filter_json)
    osm = pyrosm.OSM(path, keep_metadata=False, progress=False)
    keys = sorted(custom)
    data = osm.get_data_by_custom_criteria(
        custom_filter=custom, filter_type="keep", tags_as_columns=keys
    )
    return data if data is not None else gpd.GeoDataFrame()


def features_from_polygon(polygon: BaseGeometry, tags: dict[str, Any]) -> gpd.GeoDataFrame | None:
    """Features with ``tags`` (osmnx format: ``{key: True}`` or ``{key: [values]}``)
    that intersect ``polygon``, from the local data. None if there are none.

    The result is in lon/lat (EPSG:4326), with a column for each key in
    ``tags`` and the tag columns of pyrosm, as from
    :func:`osmnx.features_from_polygon`.
    """
    custom = {k: (True if v is True else sorted(v if isinstance(v, list) else [v]))
              for k, v in tags.items()}
    data = _features(str(crop(polygon)), json.dumps(custom, sort_keys=True))
    if len(data) == 0:
        return None
    data = data[data.intersects(polygon)]
    if len(data) == 0:
        return None
    if data.crs is None:
        data = data.set_crs("EPSG:4326")
    return expand_tags(data)


def expand_tags(data: gpd.GeoDataFrame) -> gpd.GeoDataFrame:
    """Copy of ``data`` with a column for each tag in the JSON ``tags`` column
    (osmnx gives each tag a column; pyrosm keeps most of them as JSON).

    Existing columns are not changed.
    """
    data = data.copy()
    if "tags" not in data.columns:
        return data
    rows = []
    for extra in data["tags"]:
        tags: dict[str, str] = {}
        if isinstance(extra, str) and extra:
            try:
                tags = {k: str(v) for k, v in json.loads(extra).items() if k not in _NOT_TAGS}
            except ValueError:
                pass
        elif isinstance(extra, dict):
            tags = {k: str(v) for k, v in extra.items() if k not in _NOT_TAGS}
        rows.append(tags)
    expanded = pd.DataFrame(rows, index=data.index)
    new = [c for c in expanded.columns if c not in data.columns]
    for col in new:
        data[col] = expanded[col]
    # Fill values that are missing in an existing column but present in the JSON.
    for col in expanded.columns:
        if col not in new:
            data[col] = data[col].where(data[col].notna(), expanded[col])
    return data


def clear_memory_cache() -> None:
    """Forget the data read in this process (for tests)."""
    _highway_ways.cache_clear()
    _features.cache_clear()
