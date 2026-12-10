import json
import os

import geopandas as gpd
import pytest
import shapely

from vind import buildings, network, osm_local
from vind.network import BIKE_FILTERS


@pytest.fixture
def no_env(monkeypatch):
    monkeypatch.delenv(osm_local.ENV_VAR, raising=False)


# --- OSM_DATA_DIR -------------------------------------------------------------------


def test_no_env_means_overpass(no_env):
    assert osm_local.local_pbf() is None


def test_newest_pbf_is_used(monkeypatch, tmp_path):
    old, new = tmp_path / "a.osm.pbf", tmp_path / "b.osm.pbf"
    old.write_bytes(b"x")
    new.write_bytes(b"x")
    os.utime(old, (1, 1))
    (tmp_path / "notes.txt").write_text("x")
    monkeypatch.setenv(osm_local.ENV_VAR, str(tmp_path))
    assert osm_local.local_pbf() == new


def test_empty_dir_is_an_error(monkeypatch, tmp_path):
    monkeypatch.setenv(osm_local.ENV_VAR, str(tmp_path))
    with pytest.raises(osm_local.LocalDataError, match="no \\*.osm.pbf"):
        osm_local.local_pbf()


def test_tile_bounds_round_outward():
    poly = shapely.box(12.5731, 55.6412, 12.6202, 55.6888)
    assert osm_local.tile_bounds(poly) == (12.55, 55.6, 12.65, 55.7)
    exact = shapely.box(12.55, 55.6, 12.6, 55.65)
    assert osm_local.tile_bounds(exact) == (12.55, 55.6, 12.6, 55.65)


# --- Overpass filters -------------------------------------------------------------


def test_parse_filter():
    assert osm_local.parse_filter('["highway"]["area"!~"yes"]["bicycle"~"^(yes|designated)$"]["a"="b"]["c"!="d"]') == [
        ("highway", None, None), ("area", "!~", "yes"), ("bicycle", "~", "^(yes|designated)$"),
        ("a", "=", "b"), ("c", "!=", "d"),
    ]
    with pytest.raises(ValueError):
        osm_local.parse_filter('["highway"] (poly:"1 2")')


@pytest.mark.parametrize(
    "tags, bike, shared",
    [
        ({"highway": "residential"}, True, False),
        ({"highway": "residential", "access": "private"}, False, False),
        ({"highway": "motorway"}, False, False),          # "motor" in the excluded list
        ({"highway": "steps"}, False, False),
        ({"highway": "cycleway", "bicycle": "no"}, False, False),
        ({"highway": "footway"}, False, False),
        ({"highway": "footway", "bicycle": "designated"}, False, True),
        ({"highway": "footway", "bicycle": "yes", "area": "yes"}, False, False),
        ({"highway": "pedestrian", "area": "yes"}, False, False),
        ({"highway": "service", "service": "private"}, False, False),
        ({"building": "yes"}, False, False),
    ],
)
def test_bike_filters(tags, bike, shared):
    p_bike, p_shared = (osm_local.parse_filter(f) for f in BIKE_FILTERS)
    assert osm_local.matches_filter(tags, p_bike) is bike
    assert osm_local.matches_filter(tags, p_shared) is shared


# --- Conversion -------------------------------------------------------------------


def ways_frame():
    return gpd.GeoDataFrame(
        {
            "id": [1, 2, 3],
            "highway": ["residential", "steps", "residential"],
            "oneway": ["yes", None, None],
            "tags": [json.dumps({"version": 3, "oneway:bicycle": "no"}), None, "{}"],
            "nodes": [[10, 11, 12], [12, 13], [20, 21]],
        },
        geometry=[
            shapely.LineString([(12.0, 55.0), (12.001, 55.0), (12.002, 55.0)]),
            shapely.LineString([(12.002, 55.0), (12.003, 55.0)]),
            shapely.LineString([(12.5, 55.5), (12.501, 55.5), (12.502, 55.5)]),  # coord/node mismatch
        ],
        crs="EPSG:4326",
    )


def test_overpass_elements():
    elements = osm_local.overpass_elements(ways_frame(), BIKE_FILTERS)
    ways = [e for e in elements if e["type"] == "way"]
    nodes = {e["id"]: e for e in elements if e["type"] == "node"}
    assert [w["id"] for w in ways] == [1]  # steps filtered out; way 3 has a mismatch
    assert ways[0]["tags"] == {"highway": "residential", "oneway": "yes", "oneway:bicycle": "no"}
    assert set(nodes) == {10, 11, 12}
    assert (nodes[11]["lat"], nodes[11]["lon"]) == (55.0, 12.001)


def test_overpass_elements_area():
    area = shapely.box(11.0, 54.0, 11.5, 54.5)  # contains no way
    assert osm_local.overpass_elements(ways_frame(), BIKE_FILTERS, area=area) == []


def test_expand_tags():
    data = gpd.GeoDataFrame(
        {"building": ["yes", "house"], "height": [None, "7"],
         "tags": [json.dumps({"building:levels": "4", "height": "12", "version": 2}), None]},
        geometry=[shapely.box(0, 0, 1, 1), shapely.box(2, 2, 3, 3)], crs="EPSG:4326",
    )
    out = osm_local.expand_tags(data)
    assert out["building:levels"].tolist()[0] == "4"
    assert out["height"].tolist() == ["12", "7"]  # filled from JSON; existing kept
    assert "version" not in out.columns


# --- Use by the download functions ------------------------------------------------


def test_downloads_use_local_data(monkeypatch, tmp_path):
    (tmp_path / "x.osm.pbf").write_bytes(b"x")
    monkeypatch.setenv(osm_local.ENV_VAR, str(tmp_path))
    calls = []
    monkeypatch.setattr(osm_local, "features_from_polygon",
                        lambda polygon, tags: calls.append(("features", tags)) or None)

    def no_overpass(*args, **kwargs):
        raise AssertionError("Overpass must not be used")

    monkeypatch.setattr(buildings.ox, "features_from_polygon", no_overpass)
    monkeypatch.setattr(network.ox, "graph_from_polygon", no_overpass)
    monkeypatch.setattr(osm_local, "graph_from_polygon",
                        lambda polygon, filters, **kw: calls.append(("graph", filters)) or (_ for _ in ()).throw(RuntimeError("stop")))
    polygon = shapely.box(12.6, 55.66, 12.61, 55.67)
    surface = buildings.download_surface(polygon)
    assert len(surface.buildings) == 0
    assert calls[0] == ("features", {"building": True})
    from vind.gpx import RoutePoints
    import numpy as np
    with pytest.raises(RuntimeError, match="stop"):
        network.download_network(RoutePoints(lat=np.array([55.66, 55.661]), lon=np.array([12.6, 12.601])))
    assert calls[-1] == ("graph", BIKE_FILTERS)
