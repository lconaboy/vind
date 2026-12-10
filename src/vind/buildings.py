"""Buildings and land cover from OpenStreetMap, for the urban wind model.

The urban wind model (:mod:`vind.urban_wind`) needs:

- the footprint and the height of each building, and
- the roughness length ``z0`` of the ground between the buildings (land
  cover: water, grass, forest, ...).

OpenStreetMap often has no height for a building. :func:`building_heights`
fills in the missing heights with the rules of ``doc/urban_wind.md``
(section 6.1). These rules and the ``z0`` values of :data:`LAND_COVER_Z0`
are first estimates. They must be checked (see the doc).
"""

from __future__ import annotations

import math
import re
from dataclasses import dataclass
from functools import cached_property

import numpy as np
import osmnx as ox
import pandas as pd
import shapely
from osmnx._errors import InsufficientResponseError
from pyproj import CRS
from scipy.spatial import cKDTree
from shapely.geometry.base import BaseGeometry

from vind import osm_local
from vind.network import use_default_cache

LEVEL_HEIGHT = 3.0
"""Height of one storey [m]. CHECK: typical value; older buildings can be higher."""
ROOF_LEVEL_HEIGHT = 1.5
"""Height added for each roof storey [m]. CHECK: half a storey, for a
pitched roof that blocks less wind than a full storey."""
NEIGHBOUR_RADIUS = 200.0
"""Radius [m] in which known heights are used for a building with no height."""
DEFAULT_HEIGHT = 10.0
"""Height [m] of a large building (footprint more than
``HOUSE_FOOTPRINT``) with no height and no neighbours with heights."""
SMALL_FOOTPRINT = 60.0
"""CHECK: footprint [m^2] below which a building with no height or storeys
is a shed, garage or hut (``SMALL_HEIGHT``). Added after the validation at
the DMI station Jægersborg (doc/validation.md): 220 of 582 buildings there
are smaller than this, all tagged only ``building=yes``."""
SMALL_HEIGHT = 3.0
"""CHECK: height [m] of a small building (one storey)."""
HOUSE_FOOTPRINT = 300.0
"""CHECK: footprint [m^2] below which a building with no height and no
neighbours with heights is a house (``HOUSE_HEIGHT``)."""
HOUSE_HEIGHT = 6.0
"""CHECK: height [m] of a house (one to two storeys)."""

IGNORED_BUILDING_VALUES = {"no", "roof", "ruins", "construction", "proposed"}
"""Values of ``building=*`` that do not block the wind near the ground
(``roof`` is a roof on posts, for example a carport or a fuel station)."""

# Height sources, kept for each building so that the quality can be checked.
SOURCE_HEIGHT = "height"
SOURCE_LEVELS = "levels"
SOURCE_SMALL = "small"
SOURCE_NEIGHBOURS = "neighbours"
SOURCE_DEFAULT = "default"

LAND_COVER_Z0: dict[tuple[str, str], float] = {
    # CHECK: all values. From the Wieringa (1993) / Davenport tables, as
    # given in doc/urban_wind.md (section 6.3). Parks and gardens have trees
    # and bushes, so they get more than short grass.
    ("natural", "water"): 0.0002,
    ("natural", "bay"): 0.0002,
    ("natural", "strait"): 0.0002,
    ("waterway", "riverbank"): 0.0002,
    ("landuse", "reservoir"): 0.0002,
    ("landuse", "basin"): 0.0002,
    ("natural", "beach"): 0.001,
    ("natural", "sand"): 0.001,
    ("leisure", "pitch"): 0.03,
    ("leisure", "golf_course"): 0.03,
    ("natural", "grassland"): 0.03,
    ("natural", "heath"): 0.03,
    ("natural", "wetland"): 0.03,
    ("landuse", "grass"): 0.03,
    ("landuse", "meadow"): 0.03,
    ("landuse", "village_green"): 0.03,
    ("landuse", "farmland"): 0.05,
    ("landuse", "recreation_ground"): 0.05,
    ("landuse", "allotments"): 0.1,
    ("landuse", "cemetery"): 0.1,
    ("leisure", "park"): 0.1,
    ("leisure", "garden"): 0.1,
    ("natural", "scrub"): 0.3,
    ("landuse", "orchard"): 0.3,
    ("landuse", "forest"): 1.0,
    ("natural", "wood"): 1.0,
}
"""Roughness length ``z0`` [m] for OpenStreetMap land-cover tags."""


@dataclass(frozen=True)
class UrbanSurface:
    """Buildings and land cover in a projected CRS (metres)."""

    crs: CRS
    buildings: np.ndarray
    """Building footprints (shapely Polygons and MultiPolygons)."""
    heights: np.ndarray
    """Building heights [m]."""
    height_source: np.ndarray
    """Source of each height: ``height``, ``levels``, ``small``,
    ``neighbours`` or ``default``."""
    land_cover: np.ndarray
    """Land-cover polygons."""
    land_z0: np.ndarray
    """Roughness length [m] of each land-cover polygon."""

    def __post_init__(self) -> None:
        if len(self.buildings) != len(self.heights):
            raise ValueError("one height for each building is necessary")
        if len(self.land_cover) != len(self.land_z0):
            raise ValueError("one z0 for each land-cover polygon is necessary")

    @cached_property
    def building_tree(self) -> shapely.STRtree:
        """Spatial index of the buildings."""
        return shapely.STRtree(self.buildings)

    @cached_property
    def land_tree(self) -> shapely.STRtree:
        """Spatial index of the land-cover polygons."""
        return shapely.STRtree(self.land_cover)


def empty_surface(crs: CRS | str) -> UrbanSurface:
    """A surface with no buildings and no land cover (open ground with the
    background ``z0`` of the wind model)."""
    empty = np.array([], dtype=object)
    return UrbanSurface(
        crs=CRS(crs), buildings=empty, heights=np.array([]), height_source=empty,
        land_cover=empty, land_z0=np.array([]),
    )


def parse_length(value: object) -> float:
    """A length [m] from an OSM tag value such as ``12``, ``12 m`` or ``40'``.

    Returns NaN if the value cannot be read.
    """
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return math.nan
    text = str(value).strip().lower().replace(",", ".")
    match = re.match(r"^([0-9]*\.?[0-9]+)\s*(m|ft|')?", text)
    if not match:
        return math.nan
    number = float(match.group(1))
    return number * 0.3048 if match.group(2) in ("ft", "'") else number


def parse_levels(value: object) -> float:
    """A number of storeys from an OSM tag value such as ``5`` or ``5;6``.

    For a list, the first value is used. Returns NaN if the value cannot be
    read.
    """
    if value is None or (isinstance(value, float) and math.isnan(value)):
        return math.nan
    match = re.match(r"^\s*([0-9]*\.?[0-9]+)", str(value))
    return float(match.group(1)) if match else math.nan


def building_heights(
    tags: pd.DataFrame,
    centroids_x: np.ndarray,
    centroids_y: np.ndarray,
    footprints: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Heights [m] of buildings from their OSM tags, and the source of each.

    The rules, in order (doc/urban_wind.md, section 6.1):

    1. ``height``.
    2. ``building:levels * LEVEL_HEIGHT``, plus ``roof:levels *
       ROOF_LEVEL_HEIGHT``.
    3. Footprint less than ``SMALL_FOOTPRINT``: ``SMALL_HEIGHT`` (sheds,
       garages).
    4. The median height of the buildings with a height from rule 1 or 2,
       in ``NEIGHBOUR_RADIUS`` of the centroid.
    5. Footprint less than ``HOUSE_FOOTPRINT``: ``HOUSE_HEIGHT``; else
       ``DEFAULT_HEIGHT``.

    ``footprints`` [m^2] are needed for rules 3 and 5; without them, rule 3
    is not used and rule 5 gives ``DEFAULT_HEIGHT``. ``min_height`` (a
    building part above the ground) is not used.
    """
    n = len(tags)
    area = np.full(n, np.inf) if footprints is None else np.asarray(footprints, dtype=float)

    def column(name: str, parse) -> np.ndarray:
        if name not in tags:
            return np.full(n, np.nan)
        return np.array([parse(v) for v in tags[name]], dtype=float)

    height = column("height", parse_length)
    levels = column("building:levels", parse_levels)
    roof = np.nan_to_num(column("roof:levels", parse_levels))

    heights = np.full(n, np.nan)
    source = np.full(n, SOURCE_DEFAULT, dtype=object)
    ok = np.isfinite(height) & (height > 0)
    heights[ok], source[ok] = height[ok], SOURCE_HEIGHT
    use = ~ok & np.isfinite(levels) & (levels > 0)
    heights[use] = levels[use] * LEVEL_HEIGHT + roof[use] * ROOF_LEVEL_HEIGHT
    source[use] = SOURCE_LEVELS

    known = np.isfinite(heights)
    small = ~known & (area < SMALL_FOOTPRINT)
    heights[small], source[small] = SMALL_HEIGHT, SOURCE_SMALL
    missing = np.flatnonzero(~np.isfinite(heights))
    if known.any() and len(missing):
        tree = cKDTree(np.column_stack([centroids_x[known], centroids_y[known]]))
        known_heights = heights[known]
        near = tree.query_ball_point(
            np.column_stack([centroids_x[missing], centroids_y[missing]]), NEIGHBOUR_RADIUS
        )
        for i, idx in zip(missing, near, strict=True):
            if idx:
                heights[i] = float(np.median(known_heights[idx]))
                source[i] = SOURCE_NEIGHBOURS
    rest = ~np.isfinite(heights)
    heights[rest] = np.where(area[rest] < HOUSE_FOOTPRINT, HOUSE_HEIGHT, DEFAULT_HEIGHT)
    return heights, source


def land_cover_z0(tags: pd.DataFrame) -> np.ndarray:
    """``z0`` [m] for each land-cover feature, or NaN if the tags are unknown.

    If a feature has more than one known tag, the smallest ``z0`` is used.
    """
    z0 = np.full(len(tags), np.nan)
    for (key, value), rough in LAND_COVER_Z0.items():
        if key in tags:
            match = (tags[key] == value).to_numpy()
            z0[match] = np.fmin(z0[match], rough)
    return z0


def _land_cover_tags() -> dict[str, list[str]]:
    tags: dict[str, list[str]] = {}
    for key, value in LAND_COVER_Z0:
        tags.setdefault(key, []).append(value)
    return tags


def _areas(gdf) -> np.ndarray:
    """True for Polygons and MultiPolygons (OSM nodes and lines are left out)."""
    return np.isin(shapely.get_type_id(gdf.geometry.to_numpy()), [3, 6])


def download_surface(polygon: BaseGeometry) -> UrbanSurface:
    """Download buildings and land cover in a lat/lon polygon from OSM.

    Reads the local ``.osm.pbf`` file if ``OSM_DATA_DIR`` is set; otherwise
    uses the Overpass API through osmnx, with the same cache as
    :func:`vind.network.download_network`. The result is projected to UTM.
    """
    use_default_cache()
    buildings = _features(polygon, {"building": True})
    land = _features(polygon, _land_cover_tags())

    # Project both to the same UTM zone. An area with no features (for
    # example the open sea) gives an empty surface.
    if buildings is None and land is None:
        target = ox.projection.project_geometry(polygon)[1]
    else:
        target = ox.projection.project_gdf(buildings if buildings is not None else land).crs
    b_geoms = np.array([], dtype=object)
    heights = np.array([])
    sources = np.array([], dtype=object)
    if buildings is not None:
        buildings = buildings.to_crs(target)
        keep = _areas(buildings)
        if "building" in buildings:
            keep &= ~buildings["building"].isin(IGNORED_BUILDING_VALUES).to_numpy()
        buildings = buildings[keep]
        b_geoms = shapely.make_valid(buildings.geometry.to_numpy())
        c = shapely.centroid(b_geoms)
        heights, sources = building_heights(
            buildings, shapely.get_x(c), shapely.get_y(c), shapely.area(b_geoms)
        )

    l_geoms = np.array([], dtype=object)
    l_z0 = np.array([])
    if land is not None:
        land = land.to_crs(target)
        land = land[_areas(land)]
        z0 = land_cover_z0(land)
        ok = np.isfinite(z0)
        l_geoms = shapely.make_valid(land.geometry.to_numpy()[ok])
        l_z0 = z0[ok]

    return UrbanSurface(
        crs=CRS(target),
        buildings=b_geoms,
        heights=heights,
        height_source=sources,
        land_cover=l_geoms,
        land_z0=l_z0,
    )


def _features(polygon: BaseGeometry, tags: dict):
    """OSM features with the tags, or None if there are none.

    From the local ``.osm.pbf`` file if ``OSM_DATA_DIR`` is set
    (:mod:`vind.osm_local`); otherwise from Overpass, with retries that
    follow the rules of the public server (:mod:`vind.overpass`).
    """
    if osm_local.local_pbf() is not None:
        return osm_local.features_from_polygon(polygon, tags)
    try:
        return ox.features_from_polygon(polygon, tags=tags)
    except InsufficientResponseError:
        return None
