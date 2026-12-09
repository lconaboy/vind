"""Wind at the cyclist, with the effects of buildings and open terrain.

This is method B of ``doc/urban_wind.md``. For each point and each wind
direction sector, the module calculates a **transfer function**:

- ``K``: the wind speed at the cyclist divided by the reference wind speed
  (the wind at ``reference_height``, above the buildings).
- ``D``: the change of the wind direction [degrees].

``K`` and ``D`` depend only on the geometry, so they are calculated one time
for each route. Then, for each forecast::

    u_rider     = K * u_ref
    theta_rider = theta_ref + D

The steps for one point and one sector (the wind comes from ``theta``):

1. **Roughness of the sector.** In an upwind wedge, calculate the mean
   building height ``H``, the plan area index ``lambda_p`` and the frontal
   area index ``lambda_f``. Then the displacement height ``d`` and the
   roughness length ``z0`` with the method of Bottema (1997) (default) or
   Macdonald et al. (1998). The land cover between the buildings gives a
   second ``z0``. The larger value is used.
2. **Wind above the roofs** at ``2.2 H`` from the logarithmic profile,
   fixed to the reference wind at ``reference_height``. Eliasson et al.
   (2006) found that the logarithmic profile is correct above a street
   canyon.
3. **Wind at the cyclist.**

   - In a street canyon (buildings on the two sides): a ratio of the wind
     above the roofs that depends on ``H/W``, from the measurements of
     Eliasson et al. (2006) and Nakamura and Oke (1988). Below the roofs
     the direction turns to the axis of the street (channelling). Between
     ``H/W = 0.3`` and ``0.7`` the result is mixed with the formula for
     points that are not in a canyon.
   - Elsewhere: a mix of a sheltered value (a ratio of the wind above the
     roofs) and a logarithmic profile with the land-cover ``z0`` (open
     terrain). The mix depends on the distance to the nearest upwind
     building, in building heights.

Values marked ``CHECK`` in this module are first estimates or come from
secondary sources. See ``doc/urban_wind.md``, section 14.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import shapely
from numpy.typing import ArrayLike
from pyproj import Transformer

from vind.buildings import UrbanSurface

KAPPA = 0.4
"""von Kármán constant."""

MACDONALD_A = 4.43
"""Macdonald et al. (1998) displacement coefficient, staggered arrays.
Checked against the UMEP implementation (RoughnessCalcFunctionV2.py)."""
MACDONALD_BETA = 1.0
"""Macdonald et al. (1998) drag correction, staggered arrays (UMEP)."""
DRAG_COEFFICIENT = 1.2
"""Drag coefficient of a building, Macdonald et al. (1998) (UMEP)."""


@dataclass(frozen=True)
class UrbanWindParameters:
    """Parameters of the urban wind model. See doc/urban_wind.md."""

    reference_height: float = 80.0
    """Height of the reference wind [m]. Must be well above the buildings."""
    rider_height: float = 1.2
    """CHECK: height of the wind that acts on the cyclist [m]."""
    n_sectors: int = 36
    """Number of wind direction sectors."""
    sector_half_angle: float = 15.0
    """Half the angle of the upwind wedge [degrees]."""
    sector_length: float = 500.0
    """Length of the upwind wedge [m]."""
    canyon_search: float = 40.0
    """Maximum distance [m] from the point to a building on each side of a
    street canyon."""
    canyon_offsets: tuple[float, ...] = (-10.0, 0.0, 10.0)
    """Positions along the street [m] where the canyon is measured. A canyon
    needs buildings on the two sides at most of these positions."""
    isolated_aspect: float = 0.3
    """``H/W`` below which a street is not a canyon (isolated roughness
    flow, Oke 1988)."""
    skimming_aspect: float = 0.7
    """``H/W`` above which the flow skims over the street (Oke 1988). From
    ``isolated_aspect`` to this value, the canyon formula is mixed with the
    formula for points that are not in a canyon."""
    above_roof_height: float = 2.2
    """Height of the wind above the roofs [building heights] to which the
    canyon ratios refer. The reference sonic (R4) of Eliasson et al. (2006)
    was at approximately ``2.2 H``."""
    canyon_ratio_aspects: tuple[float, ...] = (1.0, 2.1)
    """``H/W`` values of :attr:`canyon_ratios`."""
    canyon_ratios: tuple[float, ...] = (0.5, 0.25)
    """CHECK: wind speed near the street / wind at ``above_roof_height``.

    - ``H/W = 2.1``: 0.25. Eliasson et al. (2006), Fig. 8b: mean of the
      seven wind sectors at the lowest sonic (``0.25 H``). The range is 0.15
      to 0.42. Read from the figure.
    - ``H/W = 1``: 0.5. Nakamura and Oke (1988): near the floor, 2/3 of the
      wind above the roof (from secondary sources). Multiplied by 0.75, the
      ratio of the wind at ``1.4 H`` to the wind at ``2.2 H`` in Eliasson et
      al. (2006), because the height of the roof anemometer of Nakamura and
      Oke is not known here. Weak.

    The value is interpolated linearly in ``H/W`` and is constant outside
    these points. The data are for heights of 0.06 to 0.25 H; the value is
    used at the cyclist height with no change."""
    sheltered_ratio: float = 0.2
    """CHECK: wind speed behind buildings (not in a canyon) / wind at
    ``above_roof_height``. The value for a wind across the canyon in
    Eliasson et al. (2006), which is almost constant with height. Used
    outside canyons as an extrapolation."""
    canyon_cross_direction_factor: float = -0.2
    """CHECK: factor for the part of the wind across the street, used only
    for the direction in a canyon. Negative: the wind near the street floor
    is reflected (Nakamura and Oke 1988; Eliasson et al. 2006, Fig. 7), so a
    north-west wind above a north-south street becomes a north-east wind
    below. Small: the direction is near the axis of the street except within
    approximately 10 degrees of a wind across the street. The headwind of a
    cyclist who rides along the street does not depend on the sign."""
    wake_start: float = 2.0
    """CHECK: distance downwind of a building [building heights] where the
    wind starts to recover from the shelter."""
    wake_end: float = 15.0
    """CHECK: distance downwind of a building [building heights] where the
    wind has the open-terrain value again."""
    background_z0: float = 0.1
    """CHECK: ``z0`` [m] of ground with no known land cover."""
    roughness_method: str = "bottema"
    """``"bottema"`` (Bottema 1997) or ``"macdonald"`` (Macdonald et al.
    1998) for ``d`` and ``z0`` of the buildings."""
    bottema_staggered: bool = True
    """CHECK: the equivalent regular array of the Bottema model is staggered
    (True) or normal (False). Real cities are neither."""
    bottema_spacing_ratio: float = 1.0
    """CHECK: ratio of the clear spacing along the wind to the clear spacing
    across the wind in the equivalent array (``S_xx / S_yy`` of Bottema 1997,
    Table A1). Bottema (1997) found that ``z0`` is not very sensitive to it."""


@dataclass(frozen=True)
class TransferTable:
    """The transfer function at each point, for each wind direction sector.

    Arrays with shape (points, sectors) give values for each point and
    sector. Arrays with shape (points,) give values for each point.
    """

    sectors: np.ndarray
    """Wind directions of the sectors [degrees from north, the direction the
    wind comes from]."""
    speed_factor: np.ndarray
    """``K``, shape (points, sectors)."""
    direction_change: np.ndarray
    """``D`` [degrees], shape (points, sectors), from -180 to 180."""
    street_bearing: np.ndarray
    """Direction of the street at each point [degrees from north]."""
    in_canyon: np.ndarray
    """True if the point is in a street canyon."""
    canyon_height: np.ndarray
    """Mean height of the buildings on the two sides [m] (NaN: no canyon)."""
    canyon_width: np.ndarray
    """Distance between the buildings on the two sides [m] (NaN: no canyon)."""
    height: np.ndarray
    """Mean building height in the upwind wedge [m], (points, sectors)."""
    lambda_p: np.ndarray
    """Plan area index in the upwind wedge, (points, sectors)."""
    lambda_f: np.ndarray
    """Frontal area index in the upwind wedge, (points, sectors)."""
    displacement: np.ndarray
    """Zero-plane displacement ``d`` [m], (points, sectors)."""
    z0: np.ndarray
    """Roughness length used [m], (points, sectors)."""
    params: UrbanWindParameters = field(default_factory=UrbanWindParameters)

    @property
    def aspect_ratio(self) -> np.ndarray:
        """``H/W`` of the street canyon at each point (NaN: no canyon)."""
        return self.canyon_height / self.canyon_width

    def at(self, wind_direction: ArrayLike) -> tuple[np.ndarray, np.ndarray]:
        """``K`` and ``D`` for wind directions, interpolated between sectors.

        ``wind_direction`` has shape (times,). The results have shape
        (points, times). ``D`` is interpolated as an angle.
        """
        theta = np.atleast_1d(np.asarray(wind_direction, dtype=float)) % 360.0
        step = 360.0 / len(self.sectors)
        position = (theta - self.sectors[0]) / step
        i0 = np.floor(position).astype(int) % len(self.sectors)
        i1 = (i0 + 1) % len(self.sectors)
        f = position - np.floor(position)
        k = (1 - f) * self.speed_factor[:, i0] + f * self.speed_factor[:, i1]
        d0 = np.radians(self.direction_change[:, i0])
        d1 = np.radians(self.direction_change[:, i1])
        east = (1 - f) * np.sin(d0) + f * np.sin(d1)
        north = (1 - f) * np.cos(d0) + f * np.cos(d1)
        return k, np.degrees(np.arctan2(east, north))


def rider_wind(
    table: TransferTable, speed: ArrayLike, direction: ArrayLike
) -> tuple[np.ndarray, np.ndarray]:
    """Wind speed and direction at the cyclist, shape (points, times).

    ``speed`` [m/s] and ``direction`` [degrees] are the reference wind at
    ``table.params.reference_height``, shape (times,).
    """
    k, d = table.at(direction)
    return k * np.asarray(speed, dtype=float), (np.asarray(direction) + d) % 360.0


def headwind(speed: ArrayLike, direction: ArrayLike, travel_bearing: ArrayLike) -> np.ndarray:
    """Headwind component [m/s]: ``speed * cos(direction - travel_bearing)``.

    ``direction`` is the direction the wind comes from. A wind from the
    direction of travel gives a positive headwind. A tailwind is negative.
    """
    return np.asarray(speed) * np.cos(np.radians(np.asarray(direction) - travel_bearing))


def path_bearings(lat: ArrayLike, lon: ArrayLike) -> np.ndarray:
    """Direction of travel [degrees from north] at each point of a path."""
    lat = np.asarray(lat, dtype=float)
    lon = np.asarray(lon, dtype=float)
    north = np.gradient(lat)
    east = np.gradient(lon) * np.cos(np.radians(lat))
    return np.degrees(np.arctan2(east, north)) % 360.0


def transfer_function(
    surface: UrbanSurface,
    lat: ArrayLike,
    lon: ArrayLike,
    street_bearing: ArrayLike,
    params: UrbanWindParameters | None = None,
) -> TransferTable:
    """Calculate ``K`` and ``D`` at each point, for each sector.

    Args:
        surface: Buildings and land cover (:func:`vind.buildings.download_surface`).
        lat, lon: Points [degrees].
        street_bearing: Direction of the street at each point [degrees from
            north], for example from :func:`path_bearings`.
    """
    params = params or UrbanWindParameters()
    lat = np.atleast_1d(np.asarray(lat, dtype=float))
    lon = np.atleast_1d(np.asarray(lon, dtype=float))
    phi_true = np.broadcast_to(np.asarray(street_bearing, dtype=float), lat.shape)

    to_xy = Transformer.from_crs("EPSG:4326", surface.crs, always_xy=True)
    x, y = (np.asarray(v) for v in to_xy.transform(lon, lat))
    # Bearings in the projected grid differ from true bearings by the
    # meridian convergence (about 2 degrees in Copenhagen). Find the grid
    # bearing of true north at each point.
    xn, yn = (np.asarray(v) for v in to_xy.transform(lon, lat + 1e-3))
    convergence = np.degrees(np.arctan2(xn - x, yn - y))

    sectors = np.arange(params.n_sectors) * 360.0 / params.n_sectors
    n, s = len(lat), len(sectors)
    shape = (n, s)
    out = {k: np.full(shape, np.nan) for k in ("K", "D", "H", "lp", "lf", "d", "z0")}
    in_canyon = np.zeros(n, dtype=bool)
    canyon_h = np.full(n, np.nan)
    canyon_w = np.full(n, np.nan)

    for i in range(n):
        phi = phi_true[i] + convergence[i]  # grid bearing of the street
        found, width, h_c = street_canyon(surface, x[i], y[i], phi, params)
        if found and h_c / width >= params.isolated_aspect:
            in_canyon[i] = True
            canyon_h[i], canyon_w[i] = h_c, width
        for j, theta_true in enumerate(sectors):
            theta = theta_true + convergence[i]
            m = sector_morphometry(surface, x[i], y[i], theta, params)
            k, dd = _open_or_sheltered_wind(m, params), 0.0
            if in_canyon[i]:
                k_c, d_c = _canyon_wind(m, h_c, width, theta, phi, params)
                t = canyon_weight(h_c / width, params)
                k = (1 - t) * k + t * k_c
                # Mix the directions as unit vectors.
                dd = float(np.degrees(np.arctan2(
                    t * np.sin(np.radians(d_c)), (1 - t) + t * np.cos(np.radians(d_c))
                )))
            out["K"][i, j] = k
            out["D"][i, j] = dd
            out["H"][i, j] = m.height
            out["lp"][i, j] = m.lambda_p
            out["lf"][i, j] = m.lambda_f
            out["d"][i, j] = m.displacement
            out["z0"][i, j] = m.z0

    return TransferTable(
        sectors=sectors,
        speed_factor=out["K"],
        direction_change=out["D"],
        street_bearing=np.array(phi_true, dtype=float),
        in_canyon=in_canyon,
        canyon_height=canyon_h,
        canyon_width=canyon_w,
        height=out["H"],
        lambda_p=out["lp"],
        lambda_f=out["lf"],
        displacement=out["d"],
        z0=out["z0"],
        params=params,
    )


# --- Step 1: roughness of the upwind sector ----------------------------------


def macdonald(
    height: ArrayLike, lambda_p: ArrayLike, lambda_f: ArrayLike
) -> tuple[np.ndarray, np.ndarray]:
    """Displacement height ``d`` and roughness length ``z0`` [m].

    Macdonald et al. (1998)::

        d / H  = 1 + A^(-lambda_p) (lambda_p - 1)
        z0 / H = (1 - d/H) exp(-(0.5 beta (C_D / kappa^2) (1 - d/H) lambda_f)^(-0.5))

    With no buildings (``H``, ``lambda_p`` or ``lambda_f`` zero), ``d`` and
    ``z0`` are 0.
    """
    h = np.asarray(height, dtype=float)
    lp = np.asarray(lambda_p, dtype=float)
    lf = np.asarray(lambda_f, dtype=float)
    d = h * (1 + MACDONALD_A ** (-lp) * (lp - 1))
    gap = 1 - np.divide(d, h, out=np.ones_like(d), where=h > 0)
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        x = 0.5 * MACDONALD_BETA * DRAG_COEFFICIENT / KAPPA**2 * gap * lf
        z0 = h * gap * np.exp(-(x ** -0.5))
    none = (h <= 0) | (lp <= 0) | (lf <= 0) | (gap <= 0)
    return np.where(none, 0.0, d), np.where(none, 0.0, z0)


def bottema_drag_coefficient(width: float, length: float, height: float) -> float:
    """Drag coefficient of an isolated block, Bottema (1997) eq. (7)::

        C_dh = 1.2 max(1 - 0.15 l_x/h, 0.82) min(0.65 + 0.06 w/h, 1.0)
    """
    return 1.2 * max(1 - 0.15 * length / height, 0.82) * min(0.65 + 0.06 * width / height, 1.0)


def _bottema_in_plane(length: float, dx: float, recirculation: float) -> float:
    """In-plane displacement height / h, Bottema (1997) eq. (9)."""
    sx = dx - length
    if sx >= recirculation:
        return (length + 0.33 * recirculation) / dx
    return (length + 0.33 * (2 - sx / recirculation) * sx) / dx


def bottema(
    height: float,
    width: float,
    length: float,
    lambda_f: float,
    *,
    staggered: bool = True,
    spacing_ratio: float = 1.0,
    drag_coefficient: float | None = None,
) -> tuple[float, float]:
    """Displacement height ``z_d`` and roughness length ``z0`` [m], Bottema (1997).

    The model is for a regular array of blocks of height ``h``, width ``w``
    (across the wind) and length ``l_x`` (along the wind), with frontal area
    density ``lambda_f = w h / (d_x d_y)``. The spacings ``d_x`` and ``d_y``
    come from ``lambda_f`` and ``spacing_ratio`` (clear spacing along the
    wind / clear spacing across it, as ``S_xx / S_yy`` in Table A1):

    - normal array: ``s_x = d_x - l_x``, ``s_y = d_y - w``;
    - staggered array (Fig. 2b): ``s_x = 0.5 d_x - l_x``, ``s_y = 2 d_y - w``.

    Equations (the numbers of Bottema 1997)::

        L_R + L_F = 4 L_g,   L_g = w / (1 + 0.5 w/h)                       (8)
        z_d,pl / h = (l_x + 0.33 (L_R + L_F)) / d_x        if s'_x >= L_R + L_F
                   = (l_x + 0.33 (2 - s'_x/(L_R+L_F)) s'_x) / d_x   else   (9)
        z_d = z_d,pl min(1, w / d_y)
        z0  = (h - z_d,pl) exp(-kappa / sqrt(0.5 E lambda_f C_dh))      (6, 11)

    ``s'_x = d_x - l_x`` is the clear spacing in the same lane, and ``E`` is
    the exposure correction ``2 d_y / w - 1`` for staggered arrays with
    lateral overlap (``d_y < w``, eqs. 10 and 11), else 1. In the overlap
    case, both terms of eq. (10) are evaluated with the lane spacing
    ``d_x``; this reading reproduces the model values of Table A1.
    ``C_dh`` is eq. (7) unless it is given.

    The model is valid for ``lambda_f > 0.05`` (Bottema 1997). With no
    buildings (any input zero), ``z_d`` and ``z0`` are 0.
    """
    h, w, lx, lf = float(height), float(width), float(length), float(lambda_f)
    if min(h, w, lx, lf) <= 0:
        return 0.0, 0.0
    cd = bottema_drag_coefficient(w, lx, h) if drag_coefficient is None else drag_coefficient
    area = w * h / lf  # d_x d_y: ground area for each block
    recirculation = 4 * w / (1 + 0.5 * w / h)
    r = spacing_ratio
    if staggered:
        # 0.5 d_x - l_x = r (2 d_y - w)  and  d_x d_y = area
        a, b, c = 4 * r, 2 * lx - 2 * r * w, -area
        dy = (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)
        dx = area / dy
    else:
        # (l_x + r s)(w + s) = area
        a, b, c = r, r * w + lx, lx * w - area
        s_y = (-b + np.sqrt(b * b - 4 * a * c)) / (2 * a)
        dx, dy = lx + r * s_y, w + s_y
    if dx < lx or dy <= 0:  # lambda_p > 1: no ground between the blocks
        return h, 0.0
    z_pl = h * _bottema_in_plane(lx, dx, recirculation)
    exposure = 2 * dy / w - 1 if staggered and dy < w else 1.0
    if exposure <= 0 or z_pl >= h:
        return min(z_pl, h), 0.0
    z0 = (h - z_pl) * float(np.exp(-KAPPA / np.sqrt(0.5 * exposure * lf * cd)))
    return z_pl * min(1.0, w / dy), z0


@dataclass(frozen=True)
class SectorMorphometry:
    """Morphometric parameters of one upwind wedge."""

    height: float
    """Mean building height, weighted by plan area [m]."""
    lambda_p: float
    lambda_f: float
    displacement: float
    z0_buildings: float
    z0_land: float
    upwind_distance: float
    """Distance to the nearest building in the wedge [m] (inf: none)."""
    upwind_height: float
    """Height of that building [m]."""
    frontal_width: float = 0.0
    """Mean width of the buildings across the wind, weighted by plan area
    [m]. Input ``w`` of the Bottema model."""
    streamwise_length: float = 0.0
    """``lambda_p H / lambda_f`` [m]: the length along the wind of the blocks
    of the equivalent regular array. Input ``l_x`` of the Bottema model."""

    @property
    def z0(self) -> float:
        """CHECK: the larger of the building and land-cover values."""
        return max(self.z0_buildings, self.z0_land)


def wedge(x: float, y: float, bearing: float, half_angle: float, length: float) -> shapely.Polygon:
    """Wedge (circular sector) from (x, y) towards ``bearing`` (grid degrees)."""
    b = np.radians(bearing + np.linspace(-half_angle, half_angle, 9))
    arc = np.column_stack([x + length * np.sin(b), y + length * np.cos(b)])
    return shapely.Polygon(np.vstack([[x, y], arc]))


def sector_morphometry(
    surface: UrbanSurface, x: float, y: float, bearing: float, params: UrbanWindParameters
) -> SectorMorphometry:
    """Morphometric parameters of the wedge upwind of (x, y).

    ``bearing`` is the grid direction the wind comes from. The frontal area
    of a building is its width perpendicular to the wind multiplied by its
    height (buildings are blocks).
    """
    w = wedge(x, y, bearing, params.sector_half_angle, params.sector_length)
    area = shapely.area(w)

    idx = surface.building_tree.query(w, predicate="intersects")
    clipped = shapely.intersection(surface.buildings[idx], w)
    areas = shapely.area(clipped)
    keep = areas > 0
    idx, clipped, areas = idx[keep], clipped[keep], areas[keep]
    heights = surface.heights[idx]

    if len(idx):
        b = np.radians(bearing)
        coords, which = shapely.get_coordinates(clipped, return_index=True)
        across = coords @ np.array([np.cos(b), -np.sin(b)])
        hi = np.full(len(idx), -np.inf)
        lo = np.full(len(idx), np.inf)
        np.maximum.at(hi, which, across)
        np.minimum.at(lo, which, across)
        lambda_p = float(areas.sum() / area)
        height = float(np.sum(areas * heights) / areas.sum())
        widths = hi - lo
        lambda_f = float(np.sum(widths * heights) / area)
        frontal_width = float(np.sum(areas * widths) / areas.sum())
        dist = shapely.distance(shapely.Point(x, y), clipped)
        nearest = int(np.argmin(dist))
        upwind_distance, upwind_height = float(dist[nearest]), float(heights[nearest])
    else:
        lambda_p = height = lambda_f = frontal_width = 0.0
        upwind_distance, upwind_height = np.inf, 0.0

    length = lambda_p * height / lambda_f if lambda_f > 0 else 0.0
    if params.roughness_method == "bottema":
        d, z0_b = bottema(
            height,
            frontal_width,
            length,
            lambda_f,
            staggered=params.bottema_staggered,
            spacing_ratio=params.bottema_spacing_ratio,
        )
    elif params.roughness_method == "macdonald":
        d, z0_b = macdonald(height, lambda_p, lambda_f)
    else:
        raise ValueError(f"unknown roughness method {params.roughness_method!r}")
    free = area * (1 - lambda_p)
    return SectorMorphometry(
        height=height,
        lambda_p=lambda_p,
        lambda_f=lambda_f,
        displacement=float(d),
        z0_buildings=float(z0_b),
        z0_land=_land_z0(surface, w, free, params.background_z0),
        upwind_distance=upwind_distance,
        upwind_height=upwind_height,
        frontal_width=frontal_width,
        streamwise_length=length,
    )


def _land_z0(surface: UrbanSurface, w: shapely.Polygon, free: float, background: float) -> float:
    """Mean ``z0`` of the ground between the buildings in the wedge.

    The mean is taken over ``ln(z0)``, weighted by area. Ground with no known
    land cover has ``background``. CHECK: overlapping land-cover polygons are
    not merged; if their total area is more than the free area, all of them
    are scaled down.
    """
    if free <= 0:
        return background
    idx = surface.land_tree.query(w, predicate="intersects")
    areas = shapely.area(shapely.intersection(surface.land_cover[idx], w))
    total = areas.sum()
    scale = min(1.0, free / total) if total > 0 else 0.0
    log_sum = scale * np.sum(areas * np.log(surface.land_z0[idx]))
    rest = free - scale * total
    return float(np.exp((log_sum + rest * np.log(background)) / free))


# --- Step 2 and 3: wind profiles ---------------------------------------------


def _log_profile(z: float, d: float, z0: float) -> float:
    """``ln((z - d) / z0)``, or 0 where the profile is not defined."""
    if z0 <= 0 or z - d <= z0:
        return 0.0
    return float(np.log((z - d) / z0))


def above_roof_factor(m: SectorMorphometry, z: float, params: UrbanWindParameters) -> float:
    """Wind at height ``z`` / reference wind, from the logarithmic profile.

    Eliasson et al. (2006) found that the logarithmic profile (with ``d``
    and ``z0`` fitted for each sector) is correct above the canyon. With
    their fitted values, ``u(1.4 H) / u(2.2 H)`` = 0.72 to 0.77; they
    measured 0.56 to 0.81 (Fig. 8b).
    """
    z = min(z, params.reference_height)
    ref = _log_profile(params.reference_height, m.displacement, m.z0)
    return _log_profile(z, m.displacement, m.z0) / ref if ref > 0 else 0.0


def _open_factor(z0: float, params: UrbanWindParameters) -> float:
    """Wind at the cyclist / reference wind, over open terrain with ``z0``."""
    ref = _log_profile(params.reference_height, 0.0, z0)
    return _log_profile(params.rider_height, 0.0, z0) / ref if ref > 0 else 0.0


def _open_or_sheltered_wind(m: SectorMorphometry, params: UrbanWindParameters) -> float:
    """``K`` at a point that is not in a street canyon.

    CHECK: a linear mix of the sheltered value and the open-terrain value.
    The sheltered value is ``sheltered_ratio`` times the wind at
    ``above_roof_height`` times the mean building height of the wedge, but
    not more than the open-terrain value. The weight of the open value
    increases from 0 at ``wake_start`` to 1 at ``wake_end`` building heights
    downwind of the nearest upwind building. This is not part of the
    published method B.

    Limit: the sheltered value comes from the mean of the buildings in the
    wedge. One building alone in the wedge hardly changes this mean, so the
    wake directly behind an isolated building is not modelled.
    """
    open_k = _open_factor(m.z0_land, params)
    if m.height <= 0 or not np.isfinite(m.upwind_distance):
        return open_k
    above = above_roof_factor(m, params.above_roof_height * m.height, params)
    sheltered = min(params.sheltered_ratio * above, open_k)
    x = m.upwind_distance / max(m.upwind_height, 1e-6)
    w = float(np.clip((x - params.wake_start) / (params.wake_end - params.wake_start), 0, 1))
    return w * open_k + (1 - w) * sheltered


def canyon_ratio(aspect: float, params: UrbanWindParameters) -> float:
    """Wind near the street floor / wind at ``above_roof_height``, for ``H/W``.

    See :attr:`UrbanWindParameters.canyon_ratios`.
    """
    return float(np.interp(aspect, params.canyon_ratio_aspects, params.canyon_ratios))


def canyon_weight(aspect: float, params: UrbanWindParameters) -> float:
    """Weight of the canyon formula: 0 at ``isolated_aspect``, 1 at
    ``skimming_aspect``, linear between. CHECK: the linear change."""
    lo, hi = params.isolated_aspect, params.skimming_aspect
    return float(np.clip((aspect - lo) / (hi - lo), 0, 1))


def _canyon_wind(
    m: SectorMorphometry,
    h_c: float,
    width: float,
    theta: float,
    phi: float,
    params: UrbanWindParameters,
) -> tuple[float, float]:
    """``K`` and ``D`` in a street canyon.

    Speed: :func:`canyon_ratio` times the wind at ``above_roof_height *
    h_c``. Eliasson et al. (2006, Fig. 8b) found that near the street floor
    the speed depends only a little on the wind direction, so the ratio is
    the same for all directions.

    Direction: the part along the street is kept, and the part across the
    street is multiplied by ``canyon_cross_direction_factor``. Thus the wind
    blows along the street (Eliasson et al. 2006, Fig. 7). CHECK: Soulhac et
    al. (2008) was not implemented.
    """
    u = canyon_ratio(h_c / width, params) * above_roof_factor(
        m, params.above_roof_height * h_c, params
    )
    t, p = np.radians(theta), np.radians(phi)
    # Velocity vector (the direction the air moves to), east and north.
    v = -np.array([np.sin(t), np.cos(t)])
    along = np.array([np.sin(p), np.cos(p)])
    across = np.array([np.cos(p), -np.sin(p)])
    v_new = (v @ along) * along + params.canyon_cross_direction_factor * (v @ across) * across
    if u == 0 or np.hypot(*v_new) == 0:
        return 0.0, 0.0
    theta_new = np.degrees(np.arctan2(-v_new[0], -v_new[1]))
    d = (theta_new - theta + 180.0) % 360.0 - 180.0
    return float(u), float(d)


# --- Street canyon geometry ---------------------------------------------------


def street_canyon(
    surface: UrbanSurface, x: float, y: float, phi: float, params: UrbanWindParameters
) -> tuple[bool, float, float]:
    """Find the buildings on the two sides of the street at (x, y).

    Lines perpendicular to the street (grid bearing ``phi``) go
    ``canyon_search`` metres to each side, at each of ``canyon_offsets``
    along the street. Returns (found, width W [m], height H [m]). ``found``
    is True if there are buildings on the two sides at most positions. W is
    the median distance between them, and H the median of their mean height.
    """
    p = np.radians(phi)
    along = np.array([np.sin(p), np.cos(p)])
    across = np.array([np.cos(p), -np.sin(p)])
    widths, heights = [], []
    for offset in params.canyon_offsets:
        origin = np.array([x, y]) + offset * along
        sides = []
        for sign in (1.0, -1.0):
            end = origin + sign * params.canyon_search * across
            ray = shapely.LineString([origin, end])
            idx = surface.building_tree.query(ray, predicate="intersects")
            if len(idx) == 0:
                break
            dist = shapely.distance(
                shapely.Point(origin), shapely.intersection(surface.buildings[idx], ray)
            )
            nearest = int(np.argmin(dist))
            sides.append((float(dist[nearest]), float(surface.heights[idx[nearest]])))
        if len(sides) == 2:
            widths.append(sides[0][0] + sides[1][0])
            heights.append((sides[0][1] + sides[1][1]) / 2)
    if len(widths) * 2 <= len(params.canyon_offsets) or not widths:
        return False, np.nan, np.nan
    # A point inside a building (for example a passage) has a width of 0.
    return True, max(float(np.median(widths)), 1.0), float(np.median(heights))
