# Design note: wind at the cyclist, in open terrain and between buildings

Status: method B is implemented (`vind.buildings`, `vind.urban_wind`,
`vind.wind.open_meteo_reference_wind`). The headwind along a route
(phase 2) is in `vind.route_wind` and is used by `travel_time` and
`vind time --wind` (section 13.12). Section 13 describes the
implementation and its differences from this design. The model below the
roofs was changed after a comparison with the measurements of Eliasson et
al. (2006) (sections 13.6, 13.9 and 13.10). The roughness of the
buildings now uses Bottema (1997) by default (section 13.11). **Section 14
lists all the parts that must be checked.**

This note describes how to get the wind at the position of the cyclist
from the wind of a weather model. It includes the effects of open
terrain, buildings and trees: shelter, channelling (funnelling) and
change of direction. It replaces the elevation step of `vind.wind`
(section 3.3 of [wind.md](wind.md)).

## 1. Problem

`vind.wind` gives the wind from Open-Meteo at 10 m and 80 m above the
ground. Each value is the value for a grid cell of approximately 1 km.
The present module calculates the wind at other heights with a power law
(`u(h) = u_10 (h / 10 m)^alpha`). The exponent `alpha` comes from the
speeds at 10 m and 80 m.

This method has these problems:

1. The value of `alpha` is a mean for the full cell. It does not show
   the difference between a park and a street between tall buildings in
   the same cell.
2. The power law does not apply below the height of the buildings. Between
   buildings, the wind can be much weaker than the power law gives
   (shelter), or stronger (channelling along a street, gaps between
   buildings).
3. Buildings change the direction of the wind. In a street, the wind
   near the ground usually blows along the street. For the power model,
   the direction is as important as the speed, because the headwind is
   `w = u cos(theta - theta_travel)`.
4. The effect of the buildings depends on the wind direction. A street
   from north to south is sheltered from a west wind, but a north wind
   blows along it.
5. The cyclist is at approximately 1 to 1.5 m above the ground, not at
   10 m.

## 2. Scales

The design separates two scales:

| Scale | Size | Source | What it gives |
|---|---|---|---|
| Weather (mesoscale) | 1 km and more, 15 min | Open-Meteo | The wind above the buildings, which changes slowly in space. |
| Local (microscale) | 1 to 500 m | Geometry of buildings, trees and land cover | The change from the wind above the buildings to the wind at the cyclist. |

Above a height of approximately 2 to 5 times the mean building height
(the top of the roughness sublayer), the wind is approximately the same
over the full area. Below this height, the wind depends on the local
geometry. The weather model gives good values above this height, and the
local model does the rest.

## 3. Architecture

### 3.1 Reference wind

The weather part gives a **reference wind** `u_ref(t)`, `theta_ref(t)`
at a reference height `z_ref` above the roughness sublayer. The proposed
value is `z_ref = 80 m` (an Open-Meteo level). Section 4 gives the
details.

### 3.2 Transfer function

The local part gives, for each point of the route and each wind
direction sector, two values:

```
u_rider     = K(point, theta_ref) * u_ref
theta_rider = theta_ref + D(point, theta_ref)
```

- `K` is the **speed factor**: the wind speed at the cyclist divided by
  the reference speed.
- `D` is the **direction change** [degrees].

`K` and `D` depend only on the geometry. They do not depend on the
weather. Thus, the module calculates them one time for each route and
each sector, and keeps them in a cache. After that, each new forecast
needs only a look-up and a multiplication.

Proposed sectors: 36 sectors of 10 degrees. Between sectors, the module
interpolates linearly. `D` is interpolated as an angle (section 3.4 of
[wind.md](wind.md)).

The headwind for the power model at each point and time is:

```
w = K u_ref cos(theta_ref + D - theta_travel)
```

where `theta_travel` is the direction of travel, clockwise from north.

### 3.3 Why this architecture

- The calculation of `K` and `D` can be slow (it needs the geometry of
  many buildings), but it is done only one time.
- Three methods (section 5) can calculate `K` and `D`. All of them give
  the same output. Thus, a simple method can be used first and replaced
  later. The other parts of the code do not change.
- A table of `K` and `D` is easy to check and to plot (for example, a map
  of `K` for a west wind).

## 4. Reference wind from Open-Meteo

Two options:

**Option 1 (proposed): use the 80 m wind directly.** `u_ref` is the
interpolated 80 m speed and `theta_ref` the 80 m direction from
`vind.wind` (horizontal interpolation only). For most European cities,
80 m is above the roughness sublayer. If the mean building height is more
than approximately 20 m, a higher level is necessary (Open-Meteo hourly
data has 120 m and 180 m).

**Option 2: calculate from the 10 m wind.** Use the logarithmic profile
with a roughness length for the full cell, `z0_cell`:

```
u_* = kappa u_10 / ln(10 / z0_cell)
u_ref = (u_* / kappa) ln(z_ref / z0_cell)
```

with `kappa = 0.4`. `z0_cell` is not given by Open-Meteo. It would be a
mean of the land-cover roughness (section 6.3) over the cell. This is
the method of wind-resource tools such as WAsP.

Option 1 has fewer assumptions. Option 2 can be used as a check, or if
the 80 m data is missing.

The 10 m wind has another use: the ratio `u_80 / u_10` shows the
stability of the atmosphere (high at night, low on sunny afternoons).
The local model assumes neutral stability (section 9). This ratio can
show when that assumption is wrong.

## 5. Methods for the transfer function

### 5.1 Method A: shelter heuristic

For each point and each sector, the module looks upwind for obstacles
(buildings, rows of trees) in a distance of 10 to 20 times the obstacle
height. An obstacle of height `H` at a distance `x` upwind gives a
speed factor from wind-break data, for example a linear increase from
approximately 0.3 at `x = 2 H` to 1 at `x = 15 H`. With no obstacles,
the open-terrain profile of method B is used.

- Advantage: simple and fast. Needs only footprints and heights.
- Disadvantages: no channelling, no change of direction (`D = 0`). The
  parameters are not well defined for groups of buildings.

Use: a first version, or a fallback when the geometry is not complete.

### 5.2 Method B (proposed): morphometric and street-canyon model

This method uses parameters of the urban form (morphometric parameters)
from published wind-tunnel and field data. It has three steps.

**Step 1: roughness for each sector.** In an upwind sector (proposed: 
width 30 degrees, length 500 m) the module calculates from the buildings:

| Parameter | Definition |
|---|---|
| `H` | Mean building height, weighted by the plan area. |
| `lambda_p` | Plan area index: the area of the roofs divided by the area of the sector. |
| `lambda_f(theta)` | Frontal area index: the area of the building faces that are perpendicular to the wind, divided by the area of the sector. |

The zero-plane displacement `d` and the roughness length `z0` come from
the method of Macdonald et al. (1998):

```
d / H  = 1 + A^(-lambda_p) (lambda_p - 1)
z0 / H = (1 - d/H) exp( -( 0.5 beta (C_D / kappa^2) (1 - d/H) lambda_f )^(-0.5) )
```

with `A = 4.43`, `beta = 1.0` (staggered arrays) and `C_D = 1.2`. These
constants come from wind-tunnel data. The equations and constants agree
with the implementation in the UMEP toolbox (`RoughnessCalcFunctionV2.py`),
but they were not checked against the paper itself (section 14).

Where there are no buildings (parks, water, fields), `z0` comes from the
land cover (section 6.3) and `d = 0`.

The length of the sector controls how far upwind the surface has an
effect. After a change of roughness, a new boundary layer grows with the
distance `x`, approximately as `delta = 0.28 z0 (x / z0)^0.8` (Wieringa,
1993). The length of 500 m makes sure that this layer is deeper than the
height of the cyclist for all usual values of `z0`.

**Step 2: wind at the top of the buildings.** From the reference wind,
with the logarithmic profile:

```
u_*    = kappa u_ref / ln((z_ref - d) / z0)
u_H    = (u_* / kappa) ln((H - d) / z0)
```

For open terrain (`d = 0`), the module calculates the wind at the
cyclist height `z_r` directly with `ln(z_r / z0)`, and step 3 is not
necessary.

**Step 3: wind in the street.** Below the top of the buildings, the
module uses an exponential profile (Cionco, 1965; Macdonald, 2000):

```
u(z) = u_H exp( a (z / H - 1) )
```

**Replaced in the implementation** (section 13.6): the measurements of
Eliasson et al. (2006) do not show an exponential decrease below the roofs.

The attenuation coefficient `a` increases with the density of the
buildings. Macdonald (2000) gives `a` as a function of `lambda_f`
(approximately `a = 9.6 lambda_f`). A secondary source gives this value,
for cube arrays with `lambda_f` less than approximately 0.3. The
implementation uses `min(lambda_f, 0.3)` (section 14).

Then the module corrects for the direction of the street. Let `phi` be
the direction of the street (from the street network, which `vind.route`
already has) and `W` the width between the buildings on the two sides.
The flow type depends on the aspect ratio `H / W` (Oke, 1988):

| `H / W` | Flow type | Effect on a wind across the street |
|---|---|---|
| less than approximately 0.3 | Isolated roughness | Almost no shelter. |
| 0.3 to 0.7 | Wake interference | Partial shelter. |
| more than approximately 0.7 | Skimming flow | The wind passes over the street. Near the ground there is a slow vortex, and the wind can be in the opposite direction. |

The wind is divided into a part along the street and a part across the
street:

- The part along the street, `u cos(theta - phi)`, continues along the
  street (channelling). The street canyon model of Soulhac et al. (2008)
  (used in the SIRANE model) gives the mean speed along the street as a
  function of `H / W`, `u_H` and the angle. **Not implemented:** the
  implementation keeps the part along the street from the exponential
  profile (section 13.4).
- The part across the street is reduced by a factor that depends on the
  flow type (1 for isolated roughness, near 0 for skimming flow).

The result gives `K` (the ratio of the speed of the result to `u_ref`)
and `D` (the direction of the result minus `theta_ref`). In a deep
street, `D` turns the wind to the direction of the street.

At crossings, squares and the ends of streets, there is no single street
direction. The proposal was to use step 2 with the open-terrain profile
over a short distance, and to interpolate between the two streets. The
implementation does something simpler: a point with no buildings on the
two sides is not a canyon, and it gets the value of section 13.5.

- Advantages: uses published models. Includes shelter, channelling and
  change of direction. The geometry comes from open data. Fast enough for
  long routes.
- Disadvantages: does not include local effects near tall buildings
  (downwash to the street, acceleration at corners, flow through
  passages). The models are for regular arrays of buildings; real
  cities are less regular.

### 5.3 Method C: computational fluid dynamics (CFD)

For an area and for each direction sector, a CFD model (for example
OpenFOAM, with a RANS or LES turbulence model) calculates the wind
field around the buildings. The result is a map of `K` and `D` at the
cyclist height. Studies of pedestrian wind comfort use this method (see
the reviews of Blocken and co-workers).

- Advantages: the most accurate method. Includes all local effects.
- Disadvantages: a lot of work to set up, large computer time (hours for
  each sector and area), and the result depends on the settings of the
  model. Suitable only for a fixed area that is used frequently.

Use: possible future work, or to check method B in a small area.

## 6. Data

### 6.1 Buildings

| Source | Coverage | Heights | Notes |
|---|---|---|---|
| OpenStreetMap (`building=*`) | World | `height`, `building:levels`, `roof:levels`, `min_height` on some buildings | `vind.network` already uses osmnx, which can download buildings (`features_from_polygon`). Many buildings have no height. |
| Danmarks Højdemodel (DHM) | Denmark | Surface model (DSM) minus terrain model (DTM), 0.4 m grid | Gives the height of all buildings and trees. From Dataforsyningen (free, needs registration). Best source for Copenhagen. |
| Overture Maps, EUBUCCO, Microsoft / Google building footprints | Large areas | Heights for many buildings | Alternatives where OSM is not complete. |

Rules for missing heights (proposal):

1. Use `height` if it is given.
2. Else use `building:levels x 3.0 m` (plus `roof:levels x 1.5 m` if
   given).
3. Else use the median height of the buildings near it (for example,
   in 200 m) that have a height.
4. Else use a default value (for example 10 m), and write a warning.

**Implemented rules** (after the validation at the DMI station
Jægersborg, [validation.md](validation.md)): 1, 2, then footprint less
than 60 m^2: 3 m (sheds, garages; before the neighbour rule), then 3, then
footprint less than 300 m^2: 6 m (houses), else 10 m. The source of each
height is kept (`height`, `levels`, `small`, `neighbours`, `default`).

### 6.2 Trees

Trees give a lot of shelter. Their effect changes with the season
(leaves). Sources: the DHM surface model (Denmark), OSM `natural=tree`,
`natural=tree_row`, `landuse=forest` and `natural=wood`. Trees are more
porous than buildings: a first model can use a building with an
effective frontal area of approximately 0.3 to 0.5 times the real area in
summer, and less in winter. This value must be checked against the
literature.

### 6.3 Land cover (open terrain)

For areas without buildings, `z0` comes from the land cover. Sources:
ESA WorldCover (10 m, world), CORINE Land Cover (100 m, Europe), or OSM
`landuse=*` and `natural=*`. Typical values (Wieringa, 1993; Davenport
classification):

| Surface | `z0` [m] |
|---|---|
| Water | 0.0002 |
| Short grass, open flat land | 0.03 |
| Crops, low vegetation | 0.1 |
| Scattered obstacles | 0.25 |
| Suburbs, small towns | 0.5 |
| City centre with tall buildings | 1 to 2 |
| Forest | 1 to 2 |

### 6.4 Street width

The width `W` between buildings is measured perpendicular to the street,
from the centre line of the street to the nearest building on each side.
The street network gives the centre line and the direction `phi`.

## 7. Gusts

The ratio of gusts to mean speed (the gust factor) is larger over rough
surfaces. The present module uses the same factor for the speed and the
gusts. The proposal is a gust model from the turbulence intensity
(neutral conditions):

```
I = 1 / ln(z / z0)
u_gust = u (1 + g I)
```

with a peak factor `g` of approximately 2.5 to 3. In streets the
turbulence is higher than this model gives. For the power model, the
mean wind is more important than the gusts, so a simple model is
acceptable at first.

## 8. Changes to the code

| Module | Change |
|---|---|
| `vind.wind` | Gives the reference wind at `z_ref` (horizontal interpolation only). The present height step (power law) is removed or kept only for open terrain without buildings data. |
| `vind.buildings` (new) | Downloads buildings (and trees, land cover). Calculates the heights with the rules of section 6.1. Keeps the data in a cache, as `vind.network` does. |
| `vind.urban_wind` (new) | Calculates `K` and `D` for each point and each sector (method A or B). Keeps the tables in a cache, with the route and the method version as the key. |
| `vind.route` | Calculates the direction of travel and the headwind `w(s, t)` at each point and time. Gives `w` to `simulate` (which already accepts a function for the headwind). |
| `vind.cli` | New options: wind on or off, cyclist height, method. |
| `scripts/` | A script that plots maps of `K` and `D` for a sector, to check the results. |

The weather data has a time step of 15 minutes. A ride can take more
than 15 minutes, so the headwind must depend on time. `simulate` already
accepts functions, so the headwind can be `w(s, t)` with the time from
the start of the ride.

## 9. Assumptions and limits

1. Neutral stability. The logarithmic and exponential profiles are for
   neutral conditions. At night, or with low wind, the wind near the
   ground can be much weaker than the model gives.
2. The flow is in equilibrium with the upwind surface. Directly after a
   large change of surface (for example, from the harbour into a
   street), this is not true.
3. Buildings are blocks with flat roofs. The shape of roofs is ignored.
4. Method B does not include local effects near tall buildings
   (downwash, acceleration at corners, passages).
5. The cyclist does not change the wind, and other traffic is ignored.
6. The heights of buildings with missing data are estimates (section
   6.1). The quality of the result depends on the quality of the
   building data.

## 10. Validation

There is not much measured wind data at street level. Proposed checks:

1. **Limits.** Check that the values of `K` are in the ranges from the
   literature (for example, `K` in deep streets with a cross wind is
   much less than in streets along the wind).
2. **Open terrain.** Compare the open-terrain profile with weather
   stations in open areas (for example DMI stations near Copenhagen).
3. **Field measurements.** Measure the wind with a portable anemometer
   (on a bicycle or by hand) at some points in streets of different
   directions and aspect ratios, on days with steady wind.
4. **Ride times.** Compare the predicted and the measured ride times on
   windy days, with and without the wind model. If the wind model is
   correct, the error must decrease.
5. **CFD.** If method C is available for a small area, compare method B
   with it.

## 11. Phases

1. **Reference wind.** Change `vind.wind` to give the wind at `z_ref`.
2. **Headwind along a route, open terrain only.** Land-cover `z0`,
   logarithmic profile to the cyclist height, direction of travel,
   headwind in `travel_time`. This gives a complete chain from forecast
   to ride time.
3. **Buildings.** `vind.buildings`, and `K` from step 1 and 2 of method
   B (roughness for each sector, exponential profile, `D = 0`).
4. **Street canyons.** Step 3 of method B: channelling and the
   direction change `D`.
5. **Trees and gusts.**
6. **Validation** (section 10). This continues during all phases.

Status (2026-12-10): phases 1 to 4 are done (method B, with the changes
of section 13); phase 2 is done in `vind.route_wind` (section 13.12);
phase 5 is not started; phase 6 is done for weather stations only
([validation.md](validation.md)).

## 12. Open questions

1. Cyclist height: 1.0 m or 1.5 m? (This changes `K` by approximately
   10 % over open grass.)
2. Building data: OSM only (works everywhere), or DHM for Denmark
   (better, but needs registration and more code)?
3. Number of sectors, and the size of the upwind sector (30 degrees,
   500 m are first proposals).
4. Trees: include from phase 3, or later?
5. Is method C (CFD) a goal of the project, or only a check?
6. Budget of Open-Meteo requests: one reference wind for each grid cell
   along the route, or one for the full route?

## 13. Implementation (method B)

### 13.1 Files

| File | Content |
|---|---|
| `src/vind/buildings.py` | `download_surface`: buildings and land cover from OSM (osmnx, same cache as the network). Height rules (section 6.1), `z0` table for land cover (section 6.3). |
| `src/vind/urban_wind.py` | `transfer_function` (gives a `TransferTable` with `K`, `D` and the morphometric values for each point and sector), `rider_wind`, `headwind`, `path_bearings`, `macdonald`. |
| `src/vind/wind.py` | `open_meteo_reference_wind`: the 80 m wind, interpolated horizontally (section 4, option 1). |
| `src/vind/route_wind.py` | `route_wind`: headwind along a route as a function of distance and time, for `travel_time` (section 13.12). |
| `src/vind/dmi.py`, `scripts/validate_dmi.py` | Validation with DMI weather stations ([validation.md](validation.md)). |
| `scripts/plot_urban_wind.py` | Calculates and plots `K`, `D`, a map of the buildings, and the wind at the cyclist at a point. |
| `tests/test_urban_wind.py` | Offline tests with synthetic buildings. |

### 13.2 Decisions for the open questions (section 12)

These are the default values. All are parameters of `UrbanWindParameters`.

| Question | Decision |
|---|---|
| Cyclist height | 1.2 m (between 1.0 and 1.5 m). |
| Building data | OSM only. DHM (Denmark) is future work. |
| Sectors | 36 sectors of 10 degrees. Upwind wedge: half-angle 15 degrees, length 500 m. |
| Trees | Not as obstacles. Forest and wood polygons are land cover with `z0` = 1 m. Single trees (OSM points) are ignored. |
| Method C | Not implemented. |
| Open-Meteo budget | One reference wind (25 points) for each call. |

### 13.3 Steps for one point

1. Convert the point to the UTM grid of the buildings. Correct all
   directions for the meridian convergence (the angle between grid north
   and true north; approximately 2 degrees in Copenhagen).
2. Find the street canyon (section 13.4). The point is in a canyon if
   there are buildings on the two sides and `H/W >= 0.3`.
3. For each sector, calculate `H`, `lambda_p`, `lambda_f`, `d`,
   `z0_buildings` (Macdonald) and `z0_land` in the upwind wedge, and the
   distance to the nearest upwind building.
4. Use `z0 = max(z0_buildings, z0_land)`.
5. Calculate `K` and `D` with section 13.4 (canyon) or 13.5 (not a canyon).

Morphometric details:

- The frontal area of a building is its width perpendicular to the wind
  multiplied by its height. Only the part of the building in the wedge is
  used.
- `z0_land` is the mean of `ln(z0)` over the ground between the buildings,
  weighted by area. Ground with no known land cover has `z0` = 0.1 m.
  Overlapping land-cover polygons are not merged. If their total area is
  more than the free area, all are scaled down.

### 13.4 Street canyon

The canyon is measured at three positions along the street (-10 m, 0 m,
+10 m). At each position, two lines perpendicular to the street go 40 m to
each side. The nearest building on each line gives a distance and a
height. If there are buildings on the two sides at two or more positions,
`W` is the median of the total distance and `H` the median of the mean
height.

In a canyon (section 13.6 gives the reasons):

```
u_top = wind at 2.2 H from the logarithmic profile (section 13.6)
K_c   = r(H/W) u_top / u_ref
D_c   = direction of (along part, -0.2 x cross part) - theta
t     = clip((H/W - 0.3) / (0.7 - 0.3), 0, 1)
K     = (1 - t) K_nc + t K_c       (K_nc from section 13.5)
D     = mean of 0 and D_c as unit vectors, weights (1 - t) and t
```

`r(H/W)` is 0.5 for `H/W <= 1`, 0.25 for `H/W >= 2.1`, and linear between.
The speed in the canyon is the same for all wind directions. The
direction turns to the axis of the street. The small negative factor for
the cross part gives the reflection that Eliasson et al. (2006) observed
(a north-west wind above a north-south street becomes a north-east wind
in the street). For a wind exactly across the street, `D_c` = 180 degrees
(the lower part of the vortex). A cyclist who rides along the street
feels only the part along the street, so the sign of the factor does not
change the headwind.

### 13.5 Points that are not in a canyon

```
K_open      = ln(z_r / z0_land) / ln(z_ref / z0_land)
K_sheltered = min(0.2 u(2.2 H) / u_ref, K_open)     (H of the wedge)
w           = clip((x/h - 2) / (15 - 2), 0, 1)
K           = w K_open + (1 - w) K_sheltered,   D = 0
```

`x` is the distance to the nearest building in the wedge, and `h` its
height. Thus, directly behind buildings (`x < 2h`) the wind is the
sheltered value, and far from buildings (`x > 15h`) the open-terrain value.
This mix is **not part of the published method B**. It was added so that a
point in a large square or park gets the open-terrain value away from the
buildings.

### 13.6 Wind below the roofs

**First version (replaced).** Logarithmic profile to roof level, then the
exponential profile `u_H exp(a (z_r / H - 1))` with `a = 9.6 lambda_f`,
limited by the logarithmic profile at `z_r`. Section 13.8 shows that this
gave values that are probably 3 to 5 times too low.

**Present version.** The wind below the roofs is a ratio of the wind
above the roofs at `2.2 H`:

```
u_top = ln((2.2 H - d) / z0) / ln((z_ref - d) / z0)     (logarithmic profile)
canyon:     K = r(H/W) u_top          r = 0.5 (H/W <= 1) ... 0.25 (H/W >= 2.1)
sheltered:  K = 0.2 u_top             (not in a canyon, behind buildings)
```

The reasons (section 13.10 gives the data):

1. Eliasson et al. (2006) found that the logarithmic profile is correct
   above the canyon. Their reference wind was at approximately `2.2 H`.
2. In their canyon (`H/W` = 2.1), the wind at `0.25 H` was 0.15 to 0.42
   times the wind at `2.2 H` (mean 0.25) for all wind directions. For a
   wind across the street, the speed was almost constant with height from
   `0.25 H` to roof level. There was no exponential decrease.
3. Nakamura and Oke (1988) found approximately 2/3 of the roof wind near
   the floor of a canyon with `H/W` = 1. This gives `r` = 0.5 (2/3 x 0.75;
   0.75 is the ratio of the wind at `1.4 H` to the wind at `2.2 H` in
   Eliasson et al.).
4. The sheltered value (0.2) is the value for a wind across the canyon in
   Eliasson et al. This is the most sheltered case that they measured. Its
   use outside canyons is an **extrapolation**.

The values are used at the cyclist height (1.2 m, approximately `0.1 H`).
There are no data in Eliasson et al. below `0.25 H`.

### 13.7 Known limits of the implementation

- **The wake of a single building is not modelled.** The sheltered value
  comes from the mean of all the buildings in the wedge. One building
  alone in a 500 m wedge hardly changes the mean.
- **No speed-up.** Channelling changes the direction, not the speed.
  Corner and gap effects are not included.
- **Simple vortex.** The reflection of the wind near the floor is only a
  change of direction (section 13.4). The speed of the vortex is not
  modelled separately.
- **Discontinuities.** At `H/W = 0.3`, and where buildings start or stop
  on one side of the street, the model changes from the canyon formula
  to the formula of section 13.5. `K` can change suddenly at these points.
- **Gusts** are not modelled (section 7).
- **The canyon ratios come from two canyons** (`H/W` = 1 and 2.1). The
  value for `H/W` = 1 is weak (section 13.6).

### 13.8 First result with real data

`scripts/plot_urban_wind.py` was run on 2026-12-09 at the test point
(55.6615555, 12.6075816) in Copenhagen:

![Urban wind at the test point](img/urban_wind_copenhagen_2026-12-09.png)

| Value | Result |
|---|---|
| Buildings in 600 m | 750. Height from `building:levels`: 175. From neighbours: 561. Default: 14. |
| Street | Bearing 48 degrees. Canyon with `H` = 12.0 m, `W` = 35.8 m, `H/W` = 0.34 (just above the limit of 0.3). |
| Morphometry of the wedges | `H` = 8 to 14 m, `lambda_p` = 0.24 to 0.41, `lambda_f` = 0.16 to 0.35, `d` = 3.8 to 9.5 m, `z0` = 0.6 to 1.6 m. These are usual values for a European city centre. |
| `K` | 0.01 to 0.14. `D` is less than 5 degrees. |
| Wind at the cyclist | 0.1 to 0.6 m/s, for a reference wind of 2.5 to 11 m/s at 80 m. |

**The values of `K` are probably too low**, by a factor of approximately
3 to 5. Studies of pedestrian wind comfort usually give a wind at
pedestrian height of approximately 0.2 to 0.5 times the wind at 10 m over
open terrain (this range is from memory, see section 14), which is
approximately 0.15 to 0.35 times the wind at 80 m. The cause is step 3:

- The logarithmic profile gives `u_H` = approximately 0.3 to 0.45
  `u_ref` at roof level. This is reasonable.
- The exponential profile with `a` = 1.5 to 2.9 multiplies this by 0.07
  to 0.26 between roof level and 1.2 m.

The exponential profile is a mean over all the air between the
buildings, which includes the calm air in the wake of each building. A
cyclist in a street, with the street open upwind, is not in this mean.
**Update:** two published references support this conclusion (section
13.9), and correction 1 below was made with the measurements of Eliasson
et al. (2006) (sections 13.6 and 13.10). Possible corrections, as written
before:

1. In a canyon, calculate `a` from the local canyon (`H/W`), not from the
   500 m wedge.
2. Use the exponential profile only in skimming flow, and a weaker
   reduction for wide streets.
3. Calibrate `a` (or replace the canopy profile) with measurements or
   with CFD (method C) for some streets.

The direction change `D` is small at this point because the street is
wide (`H/W` = 0.34, cross factor 0.9). The change of `K` with the wind
direction comes mainly from the buildings in the upwind wedges (for
example, the largest `K` is for winds from 100 to 120 degrees, where the
buildings are lower), not from the direction of the street.

### 13.9 Second result with real data

The same run as section 13.8, with the present version of section 13.6
(2026-12-09):

![Urban wind at the test point, second version](img/urban_wind_copenhagen_2026-12-09_v2.png)

| Value | First version | Present version |
|---|---|---|
| `K` | 0.01 to 0.14 | 0.15 to 0.20 |
| Wind at the cyclist | 0.1 to 0.6 m/s | 0.5 to 1.8 m/s |
| `D` | less than 5 degrees | less than 7 degrees |

Comparison with the references of section 13.8:

- Nakamura and Oke (1988) give approximately `K` = 0.23 for sector 0 at
  this point (section 13.8). The present value is 0.16.
- With the ratio 0.69 between the wind at 80 m and at 500 m (from the
  logarithmic profile), the present values give a velocity ratio (Ng,
  2009) of 0.10 to 0.14. This is between the values for streets (0.05 to
  0.1) and for open spaces (0.3) in Hong Kong, which is reasonable for a
  city with lower buildings.

**Important:** the street at this point has `H/W` = 0.34, so the weight
of the canyon formula is only 0.1. The result comes mostly from the
sheltered value (0.2 x the wind at `2.2 H`), which is an extrapolation
(section 13.6). The canyon ratios themselves are not tested by this
point.

### 13.10 Comparison with Eliasson et al. (2006)

Eliasson et al. (2006) measured the wind in a street canyon in Göteborg
(`H` approximately 15 m, `W` = 7.1 m, `H/W` = 2.1, street 340 degrees)
with sonic anemometers at five levels in the canyon and three levels
above the roof (R4 at approximately `2.2 H`). The data were for 13
clear-sky days in 2003, 5 min means with a wind at R4 above 1.5 m/s.

**Speed in the canyon** (Fig. 8b, `M / M_R4`, read from the figure,
approximately +/- 0.05). The directions are relative to the axis of the
canyon:

| Wind direction | At `0.25 H` | `0.43 H` to `1.0 H` | At `1.4 H` |
|---|---|---|---|
| -23 to 23 (along) | 0.30 | 0.42 to 0.67 | 0.80 |
| 23 to 68 | 0.22 | 0.25 to 0.33 | 0.72 |
| 68 to 113 (across) | 0.20 | 0.18 to 0.25 | 0.74 |
| 158 to 203 (along) | 0.15 | 0.20 to 0.43 | 0.75 |
| 203 to 248 | 0.25 | 0.23 to 0.45 | 0.75 |
| 248 to 293 (across) | 0.20 | 0.17 to 0.27 | 0.56 |
| 293 to 338 | 0.42 | 0.55 to 0.65 | 0.65 |

Conclusions for the model:

1. Near the floor, the speed depends only a little on the direction. The
   difference between along and across is clear only in the upper half of
   the canyon. Thus the model uses one ratio for all directions.
2. For a wind across the street, the speed is almost constant with height
   (the paper: "Total wind speed, friction velocity and TKE are nearly
   constant with height from 0.25 to 0.5H for cross-canyon flow"). The
   exponential profile does not agree with this.
3. The two directions along the street are different (0.30 and 0.15). The
   paper explains some differences by the change of roughness from the
   river and by the hill to the north-west. The model uses the mean.

**Direction in the canyon** (Fig. 7): in the canyon, the wind blows along
the axis of the canyon for almost all ambient directions. Only within a
few degrees of perpendicular is it different, and there the wind is
reflected ("northwesterly (southwesterly) winds become northeasterly
(southeasterly) at the lower measurement levels"). This is the reason for
the direction rule of section 13.4.

**Logarithmic profile above the canyon** (Table 2, Fig. 8b): with the
fitted `z_d` and `z0` of Table 2 (for example `z_d` = 9.6 m, `z0` = 1.8 m)
and `H` = 15 m, the logarithmic profile gives `u(1.4 H) / u(2.2 H)` =
0.72 to 0.77. The measured values are 0.56 to 0.81. This supports step 2
of the model.

**Macdonald et al. (1998) at this site** (Table 2): with the `lambda_p`
and `lambda_f` of Table 2, the function `macdonald` gives:

| Sector | `lambda_p` | `z_d` Macdonald | `z0` Macdonald | `z_d`, `z0` Bottema (paper) | `z_d`, `z0` fitted (paper) |
|---|---|---|---|---|---|
| 0 | 0.58 | 13.8 | 0.46 | 10.7, 2.1 | 7.3, 1.6 |
| 90 | 0.72 | 17.3 | 0.10 | 11.4, 2.3 | 9.5, 1.8 |
| 150 | 0.24 | 6.3 | 1.59 | 7.3, 1.5 | 8.7, 1.7 |
| 180 | 0.33 | 9.2 | 1.27 | 8.7, 1.7 | 9.6, 1.8 |
| 270 | 0.59 | 14.6 | 0.47 | 11.4, 2.2 | 9.6, 1.8 |
| 330 | 0.77 | 19.0 | 0.06 | 12.6, 2.5 | 15.1, 2.3 |

For `lambda_p` up to approximately 0.35, Macdonald agrees with the
measurements. For dense areas (`lambda_p` > 0.5), Macdonald gives a `z0`
that is 4 to 40 times too small and a `z_d` that is too large. The
Copenhagen wedges have `lambda_p` = 0.24 to 0.41, so the effect there is
small, but in dense old city centres it is large. Section 13.11 describes
Bottema (1997), which is now implemented.

### 13.11 Bottema (1997) roughness model

**Summary of the paper.** M. Bottema (1997), "Urban roughness modelling
in relation to pollutant dispersion", Atmospheric Environment 31:3059-3075.
Read in full.

- Section 2 reviews the logarithmic profile and gives requirements for a
  reliable `z0` and `z_d` from measurements: measuring heights from `2h` to
  `0.25 delta`, a boundary layer deeper than `16h`, and a fetch of
  approximately `250h`. Few experiments satisfy them.
- Section 3 gives an analytical model for `z0` and `z_d` of **regular
  groups of rectangular blocks** (height `h`, width `w` across the wind,
  length `l_x` along the wind, spacings `d_x`, `d_y`, normal or staggered
  layout):
  - `z_d` is the volume of the buildings **and of their recirculation
    zones** (triangular in cross-section, total length `L_R + L_F = 4 L_g`,
    `L_g = w / (1 + 0.5 w/h)`), divided by the ground area. An "in-plane"
    value `z_d,pl` (only the building rows, not the streets between them)
    is the measure of mutual sheltering.
  - `z0 = (h - z_d,pl) exp(-kappa / sqrt(0.5 lambda_f C_dh))`, with the drag
    coefficient of an isolated block `C_dh` from `w/h` and `l_x/h`
    (eq. 7, about 0.7 for cubes). Only the pressure drag on the buildings
    is included, so the model is valid for `lambda_f > 0.05`.
  - For staggered arrays where the buildings overlap across the wind, an
    exposure factor reduces `lambda_f` (eqs. 10, 11).
- Section 4 compares the model with 105 wind-tunnel data points (Table
  A1). The mean of `z0/h` agrees within 10 %; individual values within a
  factor of 2.1 (Raupach's model: 2.6). Both models seem to overestimate
  `z0` at high densities, but the data are uncertain.
- Section 5: `z0/h` has a maximum near `lambda_f = 0.2` for cubes. The
  main parameters are `lambda_f`, `l_x/h` and the layout (staggered gives
  a larger `z0`). `w/h`, `s_x/s_y`, `C_dh` and `L_R + L_F` are less
  important. Because `w` and `l_x` exchange when the wind turns by 90
  degrees, `z0` depends on the wind direction for long buildings.
- Section 6: for real towns, the model gives `z0` of approximately 1 m for
  two-storey houses up to 3 m for six-storey city centres, which is more
  than the roughness classifications. Irregular heights increase `z0`.

**Useful model for vind:** equations (6) to (11). They need `h`, `w`,
`l_x`, `lambda_f` and the layout, which can be found from the buildings in
each upwind wedge.

**Implementation** (`urban_wind.bottema`, `bottema_drag_coefficient`):

```
L_R + L_F  = 4 w / (1 + 0.5 w/h)                                        (8)
z_d,pl / h = (l_x + 0.33 (L_R + L_F)) / d_x               if s_x >= L_R + L_F
           = (l_x + 0.33 (2 - s_x / (L_R + L_F)) s_x) / d_x    else       (9)
z_d        = z_d,pl min(1, w / d_y)
z0         = (h - z_d,pl) exp(-kappa / sqrt(0.5 E lambda_f C_dh))      (6, 11)
C_dh       = 1.2 max(1 - 0.15 l_x/h, 0.82) min(0.65 + 0.06 w/h, 1.0)    (7)
```

`s_x = d_x - l_x` is the clear spacing in the same lane. `E = 2 d_y / w -
1` for staggered arrays with overlap (`d_y < w`), else 1. In the overlap
case, both terms of eq. (10) are evaluated with the lane spacing `d_x`.
**This reading of eq. (10) is an interpretation:** it is the one that
reproduces the model values in Table A1.

**From the OSM buildings to the model inputs** (an equivalent regular
array for each wedge; **not from the paper**):

| Input | Value |
|---|---|
| `h` | Mean building height in the wedge, weighted by plan area. |
| `lambda_f` | Frontal area index of the wedge (as for Macdonald). |
| `w` | Mean width of the buildings across the wind, weighted by plan area. |
| `l_x` | `lambda_p h / lambda_f`, so that the array has the measured `lambda_p` (because `lambda_p = (l_x / h) lambda_f` for a regular array). |
| `d_x`, `d_y` | From `w h / lambda_f = d_x d_y` and a ratio of 1 between the clear spacings along and across the wind. |
| Layout | Staggered. |

**Check against the paper (Table A1).** For 36 rows of Table A1 (cubes,
blocks, screens, cylinders; normal and staggered; with and without
overlap), the implementation reproduces the model values `z0/h(B)` of the
paper with a median ratio of 1.00. 32 rows are within 3 %. The other four
are 0.85 to 1.20: three rows of Visser (1987), for which Bottema changed
the inputs for sloping roofs, and one row of Hussain (1978) with
`lambda_p` = 0.5. 15 rows are tests (`test_bottema_reproduces_table_a1`).

**Check at Göteborg (Table 2 of Eliasson et al. 2006).** The width `w` is
not known, so 20, 40 and 80 m were tried:

| Sector | `lambda_p` | `z_d`, `z0` Bottema here (`w` = 20 to 80 m) | Macdonald | Bottema (paper) | Fitted (paper) |
|---|---|---|---|---|---|
| 0 | 0.58 | 11.1 to 12.8, 0.53 to 0.87 | 13.8, 0.46 | 10.7, 2.1 | 7.3, 1.6 |
| 90 | 0.72 | 12.8 to 15.8, 0.23 to 0.48 | 17.3, 0.10 | 11.4, 2.3 | 9.5, 1.8 |
| 150 | 0.24 | 5.3 to 6.8, 0.85 to 1.29 | 6.3, 1.59 | 7.3, 1.5 | 8.7, 1.7 |
| 180 | 0.33 | 7.2 to 8.9, 0.76 to 1.25 | 9.2, 1.27 | 8.7, 1.7 | 9.6, 1.8 |
| 330 | 0.77 | 14.0 to 17.6, 0.20 to 0.42 | 19.0, 0.06 | 12.6, 2.5 | 15.1, 2.3 |

In the dense sectors, Bottema gives a `z0` 1.2 to 7 times larger than
Macdonald, but still 2 to 12 times smaller than the measured values. The
`z0` of Eliasson et al. with "Bottema" is 0.11 to 0.125 `h` in all
sectors, so they probably used other inputs (not given in their paper).
The reason for the remaining difference is probably the one that Bottema
gives himself: real cities have irregular heights and roofs, which
increase `z0` above that of a regular array of equal blocks.

**Effect in Copenhagen** (test point, `lambda_p` = 0.24 to 0.41; `z0` and
`z_d` for every third sector, `K` for all sectors):

| | Macdonald | Bottema, staggered | Bottema, normal |
|---|---|---|---|
| `z0` [m] | 0.56 to 1.56 | 0.44 to 1.13 | 0.58 to 1.19 |
| `z_d` [m] | 3.8 to 9.5 | 3.1 to 8.0 | 3.8 to 8.8 |
| `K` | 0.144 to 0.197 | 0.151 to 0.202 | 0.145 to 0.201 |

The equivalent arrays have `w` = 36 to 74 m and `l_x` = 13 to 27 m, which
agree with the perimeter blocks of the area. `K` changes by only 2 to 5 %,
because it depends on `z0` and `z_d` only through ratios of logarithms
(section 13.6). The choice of roughness method is important mainly in
dense areas (`lambda_p` > 0.5).

**Decision:** Bottema (staggered) is the default
(`roughness_method = "bottema"`). Macdonald is still available.

### 13.12 Wind along a route (phase 2)

`vind.route_wind.route_wind` connects the model to the travel time:

1. `K` and `D` at each profile point (25 m spacing), with the direction of
   travel (`path_bearings`) as the direction of the street. Buildings and
   land cover are downloaded in a buffer of 590 m (wedge length + canyon
   search + 50 m) around the route.
2. One reference wind (80 m) from Open-Meteo at the middle point of the
   route, for the 15-minute steps from the start of the ride to
   `start + duration`. The CLI uses `duration` = 2 times the time without
   wind (at least 1 hour).
3. The headwind at each point and step, `w = K u_ref cos(theta_ref + D -
   theta_travel)`, smoothed along the route with a Gaussian filter
   (standard deviation 25 m).
4. `RouteWind.headwind(t, x)` interpolates `w` bilinearly in distance and
   time; `travel_time(..., headwind=wind.headwind)` gives it to the solver.

Because the direction of travel is the direction of the street, the
canyon model turns the wind to the axis of the road the cyclist rides on.
On a street canyon, a wind at 45 degrees to the street becomes almost a
pure headwind or tailwind (test `test_canyon_along_route_gives_headwind_along_street`).

**First run on a real route** (2026-12-10, `tests/data/crawl.gpx`,
Copenhagen, with the local OSM data of `OSM_DATA_DIR`, see the README;
the public Overpass server had refused the download):

```
vind time tests/data/crawl.gpx --power 200 --mass 70 --wind
Distance:  4.75 km
Start:     2026-12-10 12:39 UTC
Wind:      3.9 m/s from 279 deg at 80 m; at the cyclist +0.9 m/s headwind (mean)
Time:      0:09:15
No wind:   0:08:44 (wind delay 0:00:30)
```

The route goes north-west (bearing 295 to 340 degrees) against a west
wind, so the headwind is positive on all of it (0.2 to 1.6 m/s). `K` is
0.14 to 0.56 (mean 0.27): the wind at the cyclist is about a quarter of
the wind at 80 m. The run took 52 s (crop of the extract, network, 192
points x 36 sectors, Open-Meteo). The values are plausible but not
validated (validation.md, sections 2 and 3).

**Parts to check:** one reference wind for the full route (correct for
routes of some kilometres); the smoothing length (25 m, an estimate); at
crossings the direction of travel is not the direction of the cross
street, so the canyon test uses the street the cyclist rides on; the
direction of travel comes from the profile points and can be noisy on
short, curved segments.

## 14. Parts that need checking

| # | Item | Where | Status |
|---|---|---|---|
| 0 | Canyon ratios `r` = 0.25 (`H/W` = 2.1) and 0.5 (`H/W` = 1), linear between | `canyon_ratios`, `canyon_ratio_aspects` | 0.25: from Eliasson et al. (2006), Fig. 8b, read from the figure (range 0.15 to 0.42). 0.5: from Nakamura and Oke (1988) through secondary sources, and a conversion. **Most important. Check against the papers, and add data for other `H/W`.** |
| 0a | Sheltered ratio 0.2 for points that are not in a canyon | `sheltered_ratio` | **Extrapolation** of the cross-canyon value of Eliasson et al. Most of the result at the test point comes from this value (section 13.9). |
| 0b | Ratios used at 1.2 m | `canyon_ratios` | Data are for `0.06 H` to `0.25 H`. No data below `0.25 H` in Eliasson et al. |
| 0c | Direction rule: cross part x -0.2 (reflection) | `canyon_cross_direction_factor` | Qualitative agreement with Eliasson et al., Fig. 7. The value is an **estimate**. |
| 0d | Mix of canyon and non-canyon formulas from `H/W` = 0.3 to 0.7 | `canyon_weight` | **Estimate.** |
| 0e | `z0` too small for dense areas (`lambda_p` > 0.5) | `macdonald`, `bottema` | **Found** with Table 2 of Eliasson et al. (section 13.10). Bottema (the default now) is better than Macdonald, but still 2 to 12 times too small there (section 13.11). Irregular heights are not modelled. Consider a limit such as `z0 >= 0.1 H`, checked against measurements. |
| 0f | Bottema implementation | `urban_wind.bottema` | **Checked:** reproduces the model values of Bottema (1997), Table A1 (median ratio 1.00, 32 of 36 rows within 3 %). The reading of eq. (10) for overlapping staggered arrays is an interpretation that agrees with the table. |
| 0g | Equivalent regular array for the Bottema model: `w` = mean width across the wind, `l_x = lambda_p h / lambda_f`, clear spacing ratio 1, staggered | `sector_morphometry`, `bottema_staggered`, `bottema_spacing_ratio` | **Choices, not from the paper.** Real cities are not regular arrays. The model is for `lambda_f > 0.05`. |
| 1 | Macdonald (1998) equations and constants (`A` = 4.43, `beta` = 1.0, `C_D` = 1.2) | `urban_wind.macdonald` | Agree with the UMEP code. **Check against the paper.** Not the default now. |
| 2 | Canopy coefficient `a = 9.6 lambda_f` | - | **No longer used** (section 13.6). |
| 3 | Flow regime thresholds `H/W` = 0.3 and 0.7 (Oke, 1988) | `isolated_aspect`, `skimming_aspect` | Agree with several secondary sources. They depend on the length of the buildings, and are for 2-D canyons. **Check.** |
| 4 | Factor for the wind across the street (speed) | - | **No longer used.** The speed in the canyon does not depend on the direction (section 13.6). |
| 5 | Street canyon model of Soulhac et al. (2008) | - | **Not implemented.** |
| 6 | Wake mix: `wake_start` = 2 h, `wake_end` = 15 h, linear | `_open_or_sheltered_wind` | **Estimate.** Not part of method B. Compare with wind-break and building-wake data. |
| 7 | Sheltered value not more than the open-terrain value | `_open_or_sheltered_wind` | **Addition.** Replaces the limit of the first version. |
| 8 | `z0 = max(z0_buildings, z0_land)` | `SectorMorphometry.z0` | **Estimate.** Other methods add the drag of the buildings and the ground. |
| 9 | Land-cover `z0` values, and `z0` = 0.1 m for ground with no land cover | `buildings.LAND_COVER_Z0`, `background_z0` | Typical values from memory (Wieringa, 1993). **Check against the tables.** |
| 10 | Building heights: 3.0 m per storey, 1.5 m per roof storey, footprint < 60 m^2: 3 m, median of neighbours in 200 m, footprint < 300 m^2: 6 m, else 10 m | `buildings.py` | **Estimates.** The footprint rules were added because the 10 m default made a 35 m^2 shed shelter the Jægersborg station (validation.md). Near the test point (Copenhagen), no OSM building had `height`, and only about 30 % had `building:levels`. Most heights come from neighbours. **The largest source of error.** Compare with DHM. |
| 11 | Cyclist height 1.2 m | `rider_height` | **Choice.** |
| 12 | Reference height 80 m is above the roughness sublayer | `reference_height` | Correct if the buildings are lower than approximately 20 to 30 m. Check in areas with tall buildings. |
| 13 | Size of the upwind wedge (half-angle 15 degrees, length 500 m) | `sector_half_angle`, `sector_length` | **Choice.** Grimmond and Oke (1999) and UMEP use similar search distances. Check the sensitivity. |
| 14 | Canyon search: 40 m to each side, 3 positions 10 m apart | `canyon_search`, `canyon_offsets` | **Choice.** Very wide streets and squares are not canyons. |
| 15 | Neutral stability | all profiles | **Assumption** (section 9). |
| 15a | Wind along a route: one reference wind, smoothing 25 m | `route_wind` | **Choices** (section 13.12). |
| 16 | Results in real streets | - | **Not validated** in streets. Weather stations: see [validation.md](validation.md) (open terrain correct within about 5 %; trees missing; shelter by small buildings too strong). |
| 17 | References | section 15 | Given from memory, except where this table says otherwise. **Check.** |

## 15. References

The references below were given from memory and were not checked
against the source documents, except where section 14 says otherwise.
Check the details, equations and constants.

- R. W. Macdonald, R. F. Griffiths, D. J. Hall (1998). An improved
  method for the estimation of surface roughness of obstacle arrays.
  Atmospheric Environment 32:1857-1864.
- R. W. Macdonald (2000). Modelling the mean velocity profile in the
  urban canopy layer. Boundary-Layer Meteorology 97:25-45.
- I. Eliasson, B. Offerle, C. S. B. Grimmond, S. Lindqvist (2006). Wind
  fields and turbulence statistics in an urban street canyon. Atmospheric
  Environment 40:1-16. doi:10.1016/j.atmosenv.2005.03.031. **Read in full**
  (sections 13.6 and 13.10).
- Y. Nakamura, T. R. Oke (1988). Wind, temperature and stability
  conditions in an east-west oriented urban canyon. Atmospheric
  Environment 22:2691-2700. (Reference from Eliasson et al. (2006); the
  2/3 ratio is from secondary sources.)
- E. Ng (2009). Policies and technical guidelines for urban planning of
  high-density cities - air ventilation assessment (AVA) of Hong Kong.
  Building and Environment 44:1478-1488. (Velocity ratios from a secondary
  summary.)
- M. Bottema (1997). Urban roughness modelling in relation to pollutant
  dispersion. Atmospheric Environment 31(18):3059-3075.
  doi:10.1016/S1352-2310(97)00117-9. **Read in full** (section 13.11).
  (The first version of this note gave the author as "W. J. Bottema",
  which was wrong.)
- R. M. Cionco (1965). A mathematical model for air flow in a vegetative
  canopy. Journal of Applied Meteorology 4:517-522.
- C. S. B. Grimmond, T. R. Oke (1999). Aerodynamic properties of urban
  areas derived from analysis of surface form. Journal of Applied
  Meteorology 38:1262-1292.
- T. R. Oke (1988). Street design and urban canopy layer climate. Energy
  and Buildings 11:103-113.
- L. Soulhac, R. J. Perkins, P. Salizzoni (2008). Flow in a street canyon
  for any external wind direction. Boundary-Layer Meteorology
  126:365-388.
- J. Wieringa (1993). Representative roughness parameters for
  homogeneous terrain. Boundary-Layer Meteorology 63:323-363.
- R. B. Stull (1988). An Introduction to Boundary Layer Meteorology.
  Kluwer.
- B. Blocken and co-workers: reviews of CFD for pedestrian wind comfort
  and urban wind flow (for example in Building and Environment, and
  Journal of Wind Engineering and Industrial Aerodynamics).
- I. P. Castro (2017). Are urban-canopy velocity profiles exponential?
  Boundary-Layer Meteorology 164:337-351.
- UMEP (Urban Multi-scale Environmental Predictor), morphometric
  calculator, `RoughnessCalcFunctionV2.py`:
  https://github.com/UMEP-dev/UMEP-processing
- I. Troen, E. L. Petersen (1989). European Wind Atlas. Risø National
  Laboratory. (The WAsP method, roughness change.)
- Danmarks Højdemodel: https://dataforsyningen.dk
- ESA WorldCover: https://esa-worldcover.org
