import math

import numpy as np
import pandas as pd
import pytest
import shapely
from pyproj import CRS, Transformer

from vind import buildings as bl
from vind import urban_wind as uw

LAT0, LON0 = 55.66, 12.60
UTM = CRS("EPSG:32633")
_to_xy = Transformer.from_crs("EPSG:4326", UTM, always_xy=True)
X0, Y0 = _to_xy.transform(LON0, LAT0)
P = uw.UrbanWindParameters()


def surface(boxes=(), heights=(), land=(), z0=()):
    """Surface with boxes (xmin, ymin, xmax, ymax) relative to the origin."""
    def shift(b):
        return shapely.box(X0 + b[0], Y0 + b[1], X0 + b[2], Y0 + b[3])

    return bl.UrbanSurface(
        crs=UTM,
        buildings=np.array([shift(b) for b in boxes], dtype=object),
        heights=np.array(heights, dtype=float),
        height_source=np.array(["height"] * len(boxes), dtype=object),
        land_cover=np.array([shift(b) for b in land], dtype=object),
        land_z0=np.array(z0, dtype=float),
    )


def table(surf, bearing=0.0, **kwargs):
    return uw.transfer_function(surf, [LAT0], [LON0], [bearing], uw.UrbanWindParameters(**kwargs))


def open_k(z0):
    return math.log(P.rider_height / z0) / math.log(P.reference_height / z0)


# --- Macdonald ---------------------------------------------------------------


def test_macdonald_values():
    h, lp, lf = 10.0, 0.25, 0.2
    d_h = 1 + 4.43**-lp * (lp - 1)
    z0_h = (1 - d_h) * math.exp(-((0.5 * 1.0 * 1.2 / 0.4**2 * (1 - d_h) * lf) ** -0.5))
    d, z0 = uw.macdonald(h, lp, lf)
    assert d == pytest.approx(h * d_h)
    assert z0 == pytest.approx(h * z0_h)


def test_macdonald_no_buildings():
    d, z0 = uw.macdonald(0.0, 0.0, 0.0)
    assert d == 0 and z0 == 0


# --- Bottema (1997) ------------------------------------------------------------

# Rows of Bottema (1997), Table A1: lambda_f, C_dh, w/h, l_x/h, S_xx/S_yy,
# layout, and the model result z0/h(B) of the paper.
BOTTEMA_TABLE_A1 = [
    (0.11, 0.72, 1, 1, 1, "S", 0.092),     # O'Loughlin and MacDonald (1964)
    (0.25, 0.72, 1, 1, 1, "S", 0.139),
    (0.44, 0.72, 1, 1, 1, "S", 0.095),     # lateral overlap: eqs. (10), (11)
    (0.70, 0.72, 1, 1, 1, "S", 0.049),
    (0.11, 0.72, 1, 1, 1, "N", 0.053),
    (0.44, 0.72, 1, 1, 1, "N", 0.049),
    (0.70, 0.72, 1, 1, 1, "N", 0.026),
    (0.119, 0.74, 1.67, 1.67, 1, "S", 0.091),  # Counihan (1971)
    (0.25, 0.79, 2, 1, 0.5, "S", 0.123),   # Cook (1976)
    (0.20, 0.72, 1, 1, 1, "N", 0.061),     # Hussain (1978)
    (0.10, 0.91, 4, 1, 1, "N", 0.072),
    (0.60, 0.79, 1, 0.5, 1, "N", 0.094),
    (0.10, 0.70, 1, 2, 1, "N", 0.030),
    (0.24, 0.69, 0.5, 1, 4.5, "N", 0.097),  # Visser (1987)
    (0.035, 0.82, 3.125, 3.125, 1, "S", 0.027),  # Liedtke (1992)
]


@pytest.mark.parametrize("lf, cdh, w, l, ratio, layout, expected", BOTTEMA_TABLE_A1)
def test_bottema_reproduces_table_a1(lf, cdh, w, l, ratio, layout, expected):
    _, z0 = uw.bottema(
        1.0, w, l, lf, staggered=layout == "S", spacing_ratio=ratio, drag_coefficient=cdh
    )
    # The table gives three decimals, so also allow 0.001 for rounding.
    assert z0 == pytest.approx(expected, rel=0.03, abs=0.001)


def test_bottema_drag_coefficient():
    # Values of Table A1 (cubes; w/h = 4; l_x/h = 2).
    assert uw.bottema_drag_coefficient(1, 1, 1) == pytest.approx(0.72, abs=0.005)
    assert uw.bottema_drag_coefficient(4, 1, 1) == pytest.approx(0.91, abs=0.005)
    assert uw.bottema_drag_coefficient(1, 2, 1) == pytest.approx(0.70, abs=0.005)


def test_bottema_scales_with_height():
    zd1, z01 = uw.bottema(1.0, 1.0, 1.0, 0.2)
    zd10, z010 = uw.bottema(10.0, 10.0, 10.0, 0.2)
    assert zd10 == pytest.approx(10 * zd1) and z010 == pytest.approx(10 * z01)
    assert 0 < zd1 < 1


def test_bottema_no_buildings():
    assert uw.bottema(0.0, 10.0, 10.0, 0.2) == (0.0, 0.0)
    assert uw.bottema(10.0, 10.0, 10.0, 0.0) == (0.0, 0.0)


def test_roughness_method_choice():
    s = surface(boxes=[(x, 100, x + 20, 120) for x in range(-200, 200, 40)], heights=[12.0] * 10)
    m_b = uw.sector_morphometry(s, X0, Y0, 0.0, P)
    m_m = uw.sector_morphometry(s, X0, Y0, 0.0, uw.UrbanWindParameters(roughness_method="macdonald"))
    assert m_b.frontal_width > 0
    assert m_b.streamwise_length == pytest.approx(m_b.lambda_p * m_b.height / m_b.lambda_f)
    d_b, z0_b = uw.bottema(m_b.height, m_b.frontal_width, m_b.streamwise_length, m_b.lambda_f)
    assert (m_b.displacement, m_b.z0_buildings) == pytest.approx((d_b, z0_b))
    d_m, z0_m = uw.macdonald(m_m.height, m_m.lambda_p, m_m.lambda_f)
    assert (m_m.displacement, m_m.z0_buildings) == pytest.approx((float(d_m), float(z0_m)))
    with pytest.raises(ValueError):
        uw.sector_morphometry(s, X0, Y0, 0.0, uw.UrbanWindParameters(roughness_method="x"))


# --- Open terrain --------------------------------------------------------------


def test_open_grass_is_log_profile():
    t = table(surface(land=[(-2000, -2000, 2000, 2000)], z0=[0.03]))
    np.testing.assert_allclose(t.speed_factor, open_k(0.03), rtol=1e-6)
    np.testing.assert_allclose(t.direction_change, 0.0)
    assert not t.in_canyon[0]


def test_no_land_cover_uses_background():
    t = table(surface())
    np.testing.assert_allclose(t.speed_factor, open_k(P.background_z0), rtol=1e-6)


def test_water_is_windier_than_grass():
    water = table(surface(land=[(-2000, -2000, 2000, 2000)], z0=[0.0002]))
    grass = table(surface(land=[(-2000, -2000, 2000, 2000)], z0=[0.03]))
    assert np.all(water.speed_factor > grass.speed_factor)


# --- Shelter behind a building -------------------------------------------------


def test_buildings_close_upwind_give_shelter():
    # An array of 10 m x 10 m blocks, 15 m high, 25 m apart, from 20 m north
    # of the point (x/H = 1.3).
    boxes = [(x, y, x + 10, y + 10) for x in range(-300, 300, 25) for y in range(20, 600, 25)]
    t = table(surface(boxes=boxes, heights=[15.0] * len(boxes)))
    k_north = t.speed_factor[0, 0]  # wind from the north, over the blocks
    k_south = t.speed_factor[0, 18]  # wind from the south, nothing upwind
    assert k_south == pytest.approx(open_k(P.background_z0), rel=1e-6)
    assert k_north < 0.5 * k_south
    assert not t.in_canyon[0]


def test_isolated_building_does_not_increase_wind():
    # One building is not modelled as a wake (see _open_or_sheltered_wind),
    # but it must not make the wind stronger than over open ground.
    t = table(surface(boxes=[(-100, 30, 100, 50)], heights=[20.0]))
    assert t.speed_factor[0, 0] <= t.speed_factor[0, 18]


def test_building_far_upwind_has_no_shelter_effect_at_ground():
    # 400 m upwind, 10 m high: x/H = 40 > wake_end, so the open value.
    t = table(surface(boxes=[(-20, 400, 20, 420)], heights=[10.0]))
    assert t.speed_factor[0, 0] == pytest.approx(open_k(P.background_z0), rel=1e-6)


def test_sector_morphometry_counts_only_upwind_buildings():
    s = surface(boxes=[(-10, 100, 10, 120)], heights=[12.0])
    north = uw.sector_morphometry(s, X0, Y0, 0.0, P)
    south = uw.sector_morphometry(s, X0, Y0, 180.0, P)
    area = math.pi * P.sector_length**2 * (2 * P.sector_half_angle / 360)
    assert north.lambda_p == pytest.approx(400 / area, rel=0.02)  # wedge is 9-point arc
    assert north.lambda_f == pytest.approx(20 * 12 / area, rel=0.02)
    assert north.height == pytest.approx(12.0)
    assert north.upwind_distance == pytest.approx(100.0)
    assert south.lambda_p == 0 and south.height == 0


# --- Street canyon -------------------------------------------------------------

# A street from north to south, 20 m wide, between rows of 15 m buildings
# (H/W = 0.75, skimming flow).
CANYON = surface(boxes=[(-30, -400, -10, 400), (10, -400, 30, 400)], heights=[15.0, 15.0])


def test_canyon_is_found():
    t = table(CANYON, bearing=0.0)
    assert t.in_canyon[0]
    assert t.canyon_width[0] == pytest.approx(20.0, rel=0.01)
    assert t.canyon_height[0] == pytest.approx(15.0)
    assert t.aspect_ratio[0] == pytest.approx(0.75, rel=0.01)


def test_canyon_turns_wind_along_street():
    t = table(CANYON, bearing=0.0)
    # A north-west wind blows along the street (from the north), reflected
    # slightly to the east (Eliasson et al. 2006, Fig. 7).
    j = 31  # sector 310 degrees
    theta = t.sectors[j]
    d = t.direction_change[0, j]
    rider = (theta + d) % 360
    assert 0 < rider < 15
    # A wind across the street is reflected near the floor.
    assert abs(t.direction_change[0, 27]) == pytest.approx(180.0)
    # Riding north into the north-west wind: almost all of the canyon wind is
    # a headwind.
    k, dd = t.at([theta])
    assert uw.headwind(k[0, 0], theta + dd[0, 0], 0.0) > 0.95 * k[0, 0]


def test_canyon_speed_is_ratio_of_wind_above_roofs():
    # H/W = 0.75 > skimming_aspect, so only the canyon formula is used.
    t = table(CANYON, bearing=0.0)
    for j in (0, 9, 31):
        m = uw.sector_morphometry(CANYON, X0, Y0, t.sectors[j], P)
        above = uw.above_roof_factor(m, P.above_roof_height * 15.0, P)
        assert t.speed_factor[0, j] == pytest.approx(
            uw.canyon_ratio(0.75, P) * above, rel=0.02
        )


def test_eliasson_canyon_ratio():
    # H/W = 2.1 (Eliasson et al. 2006): wind near the floor = 0.25 x wind at 2.2 H.
    assert uw.canyon_ratio(2.1, P) == pytest.approx(0.25)
    assert uw.canyon_ratio(3.0, P) == pytest.approx(0.25)
    assert uw.canyon_ratio(1.0, P) == pytest.approx(0.5)
    assert uw.canyon_ratio(1.55, P) == pytest.approx(0.375)


def test_canyon_weight():
    assert uw.canyon_weight(0.2, P) == 0.0
    assert uw.canyon_weight(0.5, P) == pytest.approx(0.5)
    assert uw.canyon_weight(1.0, P) == 1.0


def test_shallow_canyon_mixes_with_open_formula():
    # 15 m buildings 30 m apart: H/W = 0.5, weight 0.5.
    s = surface(boxes=[(-35, -400, -15, 400), (15, -400, 35, 400)], heights=[15.0, 15.0])
    mixed = table(s, bearing=0.0)
    assert mixed.in_canyon[0]
    no_canyon = table(s, bearing=0.0, isolated_aspect=10.0, skimming_aspect=11.0)
    canyon_only = table(s, bearing=0.0, isolated_aspect=0.0, skimming_aspect=1e-9)
    # H/W is approximately 0.5 (the grid convergence changes W a little).
    w = uw.canyon_weight(mixed.aspect_ratio[0], P)
    assert w == pytest.approx(0.5, abs=0.01)
    np.testing.assert_allclose(
        mixed.speed_factor,
        (1 - w) * no_canyon.speed_factor + w * canyon_only.speed_factor,
        rtol=1e-9,
    )


def test_wide_street_is_not_a_canyon():
    s = surface(boxes=[(-80, -400, -60, 400), (60, -400, 80, 400)], heights=[15.0, 15.0])
    t = table(s, bearing=0.0, canyon_search=100.0)  # H/W = 15 / 120 < 0.3
    assert not t.in_canyon[0]


def test_one_sided_street_is_not_a_canyon():
    s = surface(boxes=[(-30, -400, -10, 400)], heights=[15.0])
    assert not table(s).in_canyon[0]


# --- Using the table -------------------------------------------------------------


def test_interpolation_between_sectors():
    t = table(CANYON, bearing=0.0)
    k, d = t.at([5.0, 360.0, 355.0])
    assert k[0, 0] == pytest.approx(t.speed_factor[0, :2].mean())
    assert k[0, 1] == pytest.approx(t.speed_factor[0, 0])
    assert k[0, 2] == pytest.approx((t.speed_factor[0, 35] + t.speed_factor[0, 0]) / 2)


def test_rider_wind_and_headwind():
    t = table(surface(land=[(-2000, -2000, 2000, 2000)], z0=[0.03]))
    speed, direction = uw.rider_wind(t, [10.0], [270.0])
    assert speed[0, 0] == pytest.approx(10 * open_k(0.03))
    assert direction[0, 0] == pytest.approx(270.0)
    assert uw.headwind(5.0, 270.0, 270.0) == pytest.approx(5.0)  # riding west into a west wind
    assert uw.headwind(5.0, 270.0, 90.0) == pytest.approx(-5.0)


def test_path_bearings():
    east = uw.path_bearings([55.0, 55.0, 55.0], [12.0, 12.001, 12.002])
    north = uw.path_bearings([55.0, 55.001, 55.002], [12.0, 12.0, 12.0])
    np.testing.assert_allclose(east, 90.0)
    np.testing.assert_allclose(north, 0.0)


# --- Buildings -------------------------------------------------------------------


@pytest.mark.parametrize(
    "value, expected",
    [("12", 12.0), ("12 m", 12.0), ("12.5m", 12.5), ("40'", 12.192), ("7,5", 7.5),
     ("unknown", math.nan), (None, math.nan), (math.nan, math.nan)],
)
def test_parse_length(value, expected):
    result = bl.parse_length(value)
    assert (math.isnan(result) and math.isnan(expected)) or result == pytest.approx(expected)


def test_parse_levels():
    assert bl.parse_levels("5") == 5 and bl.parse_levels("5;6") == 5
    assert math.isnan(bl.parse_levels("many"))


def test_building_height_rules():
    tags = pd.DataFrame({
        "height": ["20", None, None, None],
        "building:levels": [None, "4", None, None],
        "roof:levels": [None, "1", None, None],
    })
    x = np.array([0.0, 10.0, 50.0, 5000.0])
    h, src = bl.building_heights(tags, x, np.zeros(4))
    assert h[0] == 20.0 and src[0] == bl.SOURCE_HEIGHT
    assert h[1] == 4 * bl.LEVEL_HEIGHT + bl.ROOF_LEVEL_HEIGHT and src[1] == bl.SOURCE_LEVELS
    assert h[2] == pytest.approx(np.median([20.0, h[1]])) and src[2] == bl.SOURCE_NEIGHBOURS
    assert h[3] == bl.DEFAULT_HEIGHT and src[3] == bl.SOURCE_DEFAULT


def test_building_height_rules_with_footprints():
    tags = pd.DataFrame({
        "height": ["20", None, None, None, None],
        "building:levels": [None, None, None, None, "2"],
    })
    x = np.array([0.0, 10.0, 50.0, 5000.0, 9000.0])
    area = np.array([500.0, 30.0, 500.0, 150.0, 20.0])
    h, src = bl.building_heights(tags, x, np.zeros(5), area)
    assert h[1] == bl.SMALL_HEIGHT and src[1] == bl.SOURCE_SMALL  # small, not neighbour median
    assert src[2] == bl.SOURCE_NEIGHBOURS
    assert h[3] == bl.HOUSE_HEIGHT and src[3] == bl.SOURCE_DEFAULT  # house, no neighbours
    assert h[4] == 2 * bl.LEVEL_HEIGHT and src[4] == bl.SOURCE_LEVELS  # tags first


def test_land_cover_z0():
    tags = pd.DataFrame({"natural": ["water", None, "wood"], "leisure": [None, "pitch", None]})
    np.testing.assert_allclose(bl.land_cover_z0(tags), [0.0002, 0.03, 1.0])
