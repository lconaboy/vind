# Design note: wind at the cyclist, in open terrain and between buildings

Status: method B is implemented (`vind.buildings`, `vind.urban_wind`,
`vind.wind.open_meteo_reference_wind`). The headwind along a route
(phase 2) is not connected to `travel_time` yet. Section 13 describes the
implementation and its differences from this design. **Section 14 lists
all the parts that must be checked.**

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

In a canyon:

```
u_c   = canopy profile at z_r, with roof level H (section 13.6)
along = u_c cos(theta - phi)                 (kept)
cross = u_c sin(theta - phi) * f(H/W)        (reduced)
K     = sqrt(along^2 + cross^2)
D     = direction of (along, cross) - theta
```

`f(H/W)` is 1 for `H/W <= 0.3`, 0.2 for `H/W >= 0.7`, and linear between.
The direction dependence of the canyon also comes from `lambda_f(theta)`:
for a wind along the street, the wedge contains fewer building faces
perpendicular to the wind, so `a` is smaller.

### 13.5 Points that are not in a canyon

```
K_open      = ln(z_r / z0_land) / ln(z_ref / z0_land)
K_sheltered = canopy profile at z_r, with roof level H of the wedge
w           = clip((x/h - 2) / (15 - 2), 0, 1)
K           = w K_open + (1 - w) K_sheltered,   D = 0
```

`x` is the distance to the nearest building in the wedge, and `h` its
height. Thus, directly behind buildings (`x < 2h`) the wind is the
sheltered value, and far from buildings (`x > 15h`) the open-terrain value.
This mix is **not part of the published method B**. It was added so that a
point in a large square or park gets the open-terrain value away from the
buildings.

### 13.6 Canopy profile

```
ref     = ln((z_ref - d) / z0)
u_H     = ln((H - d) / z0) / ref
canopy  = u_H exp(a (z_r / H - 1)),   a = 9.6 min(lambda_f, 0.3)
surface = ln((z_r - d) / z0) / ref    (if z_r - d > z0)
K       = min(canopy, surface)
```

The limit `min(canopy, surface)` was added during the tests. Without it, a
wedge with few buildings has a small `lambda_f`, so `a` is near 0 and the
exponential profile gives almost the roof-level wind at the cyclist
height. In a test with one building 30 m upwind, this gave `K` = 0.73,
which is two times the open-terrain value (0.37). With the limit, the
wind below the roofs is never more than the logarithmic profile.

### 13.7 Known limits of the implementation

- **The wake of a single building is not modelled.** The sheltered value
  comes from the mean of all the buildings in the wedge. One building
  alone in a 500 m wedge hardly changes the mean.
- **No speed-up.** `K` in a canyon is never more than the canopy value.
  Channelling only keeps the part of the wind along the street; it does
  not increase it. Corner and gap effects are not included.
- **No reversed flow.** In skimming flow the wind near the ground can blow
  in the opposite direction (vortex). The model only reduces the part of
  the wind across the street.
- **Discontinuities.** At `H/W = 0.3`, and where buildings start or stop
  on one side of the street, the model changes from the canyon formula
  to the formula of section 13.5. `K` can change suddenly at these points.
- **Gusts** are not modelled (section 7).
- **The first result is probably too low** (section 13.8).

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
Possible corrections (not done, because there are no measurements to
calibrate them):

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

## 14. Parts that need checking

| # | Item | Where | Status |
|---|---|---|---|
| 0 | **`K` is probably 3 to 5 times too low in streets** (section 13.8). The exponential canopy profile, with `a` from the 500 m wedge, gives too much reduction for a cyclist in a street. | `_canopy_factor` | **Most important.** Needs measurements or CFD, and probably a change of the model. The comparison range (0.2 to 0.5 of the open 10 m wind) is from memory and must also be checked. |
| 1 | Macdonald (1998) equations and constants (`A` = 4.43, `beta` = 1.0, `C_D` = 1.2) | `urban_wind.macdonald` | Agree with the UMEP code. **Check against the paper.** |
| 2 | Canopy coefficient `a = 9.6 lambda_f`, valid for `lambda_f` < 0.3 | `CANOPY_A_PER_LAMBDA_F` | From a secondary source only. **Check against Macdonald (2000).** Castro (2017) argues that the exponential form is not generally correct. |
| 3 | Flow regime thresholds `H/W` = 0.3 and 0.7 (Oke, 1988) | `isolated_aspect`, `skimming_aspect` | Agree with several secondary sources. They depend on the length of the buildings, and are for 2-D canyons. **Check.** |
| 4 | Factor for the wind across the street: 0.2 in skimming flow, linear change | `skimming_cross_factor`, `cross_factor` | **Estimate.** Replace with Soulhac et al. (2008), or calibrate. |
| 5 | Street canyon model of Soulhac et al. (2008) | - | **Not implemented.** |
| 6 | Wake mix: `wake_start` = 2 h, `wake_end` = 15 h, linear | `_open_or_sheltered_wind` | **Estimate.** Not part of method B. Compare with wind-break and building-wake data. |
| 7 | Upper limit of the canopy profile by the logarithmic profile | `_canopy_factor` | **Addition** to the published method. Check that it is reasonable. |
| 8 | `z0 = max(z0_buildings, z0_land)` | `SectorMorphometry.z0` | **Estimate.** Other methods add the drag of the buildings and the ground. |
| 9 | Land-cover `z0` values, and `z0` = 0.1 m for ground with no land cover | `buildings.LAND_COVER_Z0`, `background_z0` | Typical values from memory (Wieringa, 1993). **Check against the tables.** |
| 10 | Building heights: 3.0 m per storey, 1.5 m per roof storey, median of neighbours in 200 m, default 10 m | `buildings.py` | **Estimates.** Near the test point (Copenhagen), no OSM building had `height`, and only about 30 % had `building:levels`. Most heights come from neighbours. **The largest source of error.** Compare with DHM. |
| 11 | Cyclist height 1.2 m | `rider_height` | **Choice.** |
| 12 | Reference height 80 m is above the roughness sublayer | `reference_height` | Correct if the buildings are lower than approximately 20 to 30 m. Check in areas with tall buildings. |
| 13 | Size of the upwind wedge (half-angle 15 degrees, length 500 m) | `sector_half_angle`, `sector_length` | **Choice.** Grimmond and Oke (1999) and UMEP use similar search distances. Check the sensitivity. |
| 14 | Canyon search: 40 m to each side, 3 positions 10 m apart | `canyon_search`, `canyon_offsets` | **Choice.** Very wide streets and squares are not canyons. |
| 15 | Neutral stability | all profiles | **Assumption** (section 9). |
| 16 | Results in real streets | - | **Not validated** (section 10). |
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
