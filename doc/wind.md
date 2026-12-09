# Notes on the wind module

These notes describe how the module `vind.wind` was made, the
decisions in its design, and its assumptions. They also give the
references that you need to understand it.

Related files:

| File | Purpose |
|---|---|
| `src/vind/wind.py` | Gets the wind from Open-Meteo and interpolates it to a point. |
| `src/vind/elevation.py` | Terrain elevation from Open-Meteo. Also has `get_json`, the shared request function with retries. |
| `scripts/plot_wind.py` | Plots the past and future wind at a point. |
| `tests/test_wind.py` | Offline tests with a fake Open-Meteo server. |

## 1. Requirements

The requirements for this work were:

- Get the wind speed, the wind direction and the wind gusts at 10 m from
  Open-Meteo, in 15-minute steps.
- Interpolate the wind in latitude, longitude and elevation.
- Use `vind.elevation` to get the elevation of the point.
- Write a script that plots the past and future wind at
  (lat, lon) = (55.6615555, 12.6075816), in Copenhagen.

## 2. Process

### 2.1 Read the documentation

The first step was to read the documentation of the forecast API
(https://open-meteo.com/en/docs). The important facts are:

- The parameter `minutely_15` requests 15-minute data. The wind
  variables are `wind_speed_10m`, `wind_speed_80m`,
  `wind_direction_10m`, `wind_direction_80m` and `wind_gusts_10m`.
  Gusts are available at 10 m only.
- `past_minutely_15` and `forecast_minutely_15` give the number of
  15-minute steps before and after the current step.
- Native 15-minute data is available only in Central Europe and North
  America (models ICON-D2, ICON-D2 RUC, Météo-France AROME and NOAA
  RRFS). In other regions, Open-Meteo interpolates hourly data in time.
- `cell_selection` controls how Open-Meteo selects the grid cell:
  `land` (default) selects a land cell with an elevation near the
  requested elevation; `nearest` selects the nearest cell.
- `elevation` is "the elevation used for statistical downscaling". The
  value `nan` disables the downscaling. Then the response gives the mean
  height of the grid cell.
- A request can contain many coordinates, separated by commas. The
  response is then a list, with one item for each coordinate.

The documentation does not say that Open-Meteo interpolates in space.
It also does not say which variables the downscaling changes.

### 2.2 Test the API

The documentation did not answer all the questions. Thus, requests were
sent to the API on 2026-12-09. The results were:

| Test | Result |
|---|---|
| Format of `minutely_15` | Same as `hourly`: a `time` array and one array for each variable. Units are in `minutely_15_units`. With `timeformat=unixtime`, the times are Unix seconds (UTC). |
| Position in the response | The response gives the centre of the grid cell, for example (55.66133, 12.603256) for the target (55.6615555, 12.6075816). The value is the value of that cell. Thus, Open-Meteo does not interpolate in space. |
| Size of the grid cells | A line of points with `cell_selection=nearest` gave cells approximately 1 km apart near Copenhagen. |
| `elevation=0`, `500`, `nan` | The temperature changed (lapse-rate downscaling). The wind speed and the gusts did not change. Thus, Open-Meteo does not adjust the wind for elevation. |
| `elevation` with many coordinates | The API requires one value for each coordinate: "Parameter 'elevation' must have the same number of elements as coordinates". |
| Step counts | At 14:51 UTC, the current step was 14:45. `forecast_minutely_15=2` gave 14:45 and 15:00. `past_minutely_15=2` gave 14:15 and 14:30. A count of 0 is permitted. |
| Range | `past_days=2&forecast_days=7` gave 864 steps with no missing values. The maximum of `forecast_minutely_15` is 1536. |
| Errors | The API gives a JSON object `{"error": true, "reason": "..."}`. |
| Native or interpolated in time | Near Copenhagen, the 15-minute values of the 10 m speed agreed with a linear interpolation of the hourly values. Thus, the default (`best_match`) 10 m data is probably hourly data that is interpolated in time. The 80 m values had more decimals, so they probably come from a different model. |

These results gave two conclusions:

1. The module must interpolate in latitude and longitude itself.
2. The module must adjust the wind for elevation itself. The
   Open-Meteo `elevation` parameter does not do this.

### 2.3 Design and implementation

The design is in section 3. The implementation followed the style of
`vind.elevation`: a function that accepts a `requests.Session` (so
tests can replace it), batches of locations, and retries on HTTP 429 and
5xx. The retry code was moved from `vind.elevation._get` to a shared
function `vind.elevation.get_json`. The behaviour of
`open_meteo_elevation` did not change.

### 2.4 Tests

`tests/test_wind.py` uses a fake server. The fake server has a regular
grid of cells. Each test gives a function that sets the wind and the
ground height of each cell. The tests check that:

- A wind speed that is linear in latitude and longitude is reproduced
  exactly (linear interpolation is exact for a linear field).
- A target 70 m above the ground of the cells gets the wind at 80 m.
- With no elevation, the height is measured from the ground of each
  cell.
- A target below the ground of a cell uses the minimum height (1 m).
- A coarse model (one cell for all points) gives the value of that cell.
- Missing values (`null`) become NaN.
- 350 degrees and 10 degrees give 0 degrees.
- The shear exponent has the correct limits.

During the tests, one error was found and corrected: a direction very
near north gave 360.0 degrees, not 0 degrees.

### 2.5 Check with real data

The script `scripts/plot_wind.py` was run with real data at the target
point. The terrain elevation was 6 m. The interpolated wind speed was
3.0 m/s. The value of the nearest cell from Open-Meteo was 2.8 m/s, and
a neighbouring cell had 3.1 m/s. This agrees with the interpolation.

## 3. Design

### 3.1 Data request

`fetch_wind_cells` sends one request for all the points (maximum 100
points for each request). The parameters are:

| Parameter | Value | Reason |
|---|---|---|
| `minutely_15` | the five wind variables | 80 m data is necessary for the wind profile. |
| `wind_speed_unit` | `ms` | The power model uses m/s. |
| `timeformat` | `unixtime` | No time parsing. All times are UTC. |
| `timezone` | `auto` | Gives the time zone name for the plot. The times stay in UTC because of `unixtime`. |
| `cell_selection` | `nearest` | The selection of cells must depend only on the position, so that the cells around the target are found. |
| `elevation` | `nan` for each point | The response then gives the mean ground height of each cell, which is necessary for the elevation step. |

### 3.2 Interpolation in latitude and longitude

The grid of the model is not known in advance. With `best_match`, the
model (and its grid) depends on the region. Thus, the module finds the
cells with a stencil of points:

- The target.
- 8 points at each of the radii 1 km, 3 km and 9 km.

This is 25 points. The rings find the neighbouring cells of models with
grid spacings from approximately 1 km (regional models) to approximately
10 km (global models, for example ECMWF IFS at 9 km).

The module removes duplicate cells. It converts the cell centres to
east and north distances from the target (equirectangular projection;
the error is small at these distances). It makes a Delaunay
triangulation of the cell centres and finds the triangle that contains
the target. The weights are the barycentric coordinates of the target in
that triangle. This is linear interpolation on a triangulated irregular
network (TIN).

Fallback: the module uses the nearest cell if:

- the target is less than 1 m from a cell centre,
- there are fewer than 3 cells,
- all the cells are on a line, or
- no triangle contains the target.

This is the same as the default behaviour of Open-Meteo.

Why not bilinear interpolation? Bilinear interpolation needs a
rectangular grid in latitude and longitude. Many regional models use
rotated or projected grids. A triangulation accepts any set of points.

### 3.3 Interpolation in elevation

Note: [urban_wind.md](urban_wind.md) proposes a replacement for this
step, which includes the effects of buildings and open terrain.

Each cell has wind data at 10 m and 80 m above its own ground. The
ground of the cell is the mean terrain height in the cell. The target
has a terrain elevation `z` (from `vind.elevation`, Copernicus DEM
GLO-90) and a height above the ground `h` (default 10 m).

For each cell with ground height `z_c`, the module calculates the wind
at the height `h_c = z + h - z_c` above the ground of the cell. That
is, the wind at the same altitude above sea level as the target. Then
the module interpolates the results of the cells horizontally, with the
weights of section 3.2.

Effect: on a hill above the mean terrain of the cell, `h_c` is more
than `h`, and the wind is stronger. In a valley below the mean terrain,
`h_c` is less than `h`, and the wind is weaker.

The wind profile of each cell is a power law:

```
u(h) = u_10 (h / 10 m)^alpha
alpha = ln(u_80 / u_10) / ln(80 / 10)
```

Limits:

- `alpha` is between 0 and 0.6. A negative `alpha` (the speed decreases
  with height, for example with a low-level jet) is set to 0.
- If `u_10` or `u_80` is 0, `alpha` is 1/7 (the usual value for neutral
  conditions over open land).
- `h_c` is between 1 m and 200 m.

The gusts use the same factor `(h / 10 m)^alpha` as the speed.

The direction is interpolated between the 10 m direction and the 80 m
direction, linearly in `ln(h)`. Below 10 m, the 10 m direction is used.
Above 80 m, the 80 m direction is used.

Why a power law and not a logarithmic profile? A logarithmic profile
needs the roughness length `z_0`. With two levels, `z_0` is
`exp((u_80 ln 10 - u_10 ln 80) / (u_80 - u_10))`. This value is not
stable when `u_80` is near `u_10`. The power law has the same
information (two levels), and it is stable.

### 3.4 Interpolation of the direction

The speeds and gusts are scalars, and are interpolated as scalars. The
direction is an angle, so it cannot be interpolated as a number (the
mean of 350 degrees and 10 degrees is 180 degrees, which is wrong). The
module converts each direction to a unit vector, multiplies it by the
weight, and adds the vectors:

```
east  = sum(w_i sin(d_i))
north = sum(w_i cos(d_i))
d     = atan2(east, north)   (0 to 360 degrees)
```

For the horizontal interpolation, the weight is the interpolation weight
multiplied by the wind speed. Thus, a cell with almost no wind (and a
direction that is not reliable) has almost no effect on the direction.

The directions are meteorological: the direction that the wind comes
from, in degrees clockwise from north.

The speed is not calculated from the sum of the vectors. If the
directions of the cells are different, the sum of the vectors is
shorter than the mean speed. The mean speed is the better estimate of
the speed at the target.

## 4. Assumptions

1. The value of a grid cell is the value at the centre of the cell.
2. The wind changes linearly between neighbouring cell centres.
3. The wind follows the terrain at the scale of a grid cell, but not at
   smaller scales. The elevation step uses the difference between the
   terrain at the target and the mean terrain of the cell. It does not
   include the effects of the shape of the terrain (for example, faster
   wind on the top of a ridge, or shelter in a valley), buildings or
   trees.
4. The wind profile is a power law between 1 m and 200 m, with an
   exponent from the 10 m and 80 m speeds. In stable conditions (night,
   low wind) the real profile can be very different.
5. Gusts change with height by the same factor as the speed. In
   reality, the difference between gusts and mean speed (turbulence)
   usually decreases with height. This is an approximation.
6. The mean ground height of a cell from Open-Meteo (`elevation=nan`)
   is the height that the model uses for the 10 m level. The
   documentation calls it the "average grid-cell height", but it does
   not say whether it is the model orography or the mean of the 90 m
   terrain model.
7. All points of one request have the same time steps. The module
   checks this, and stops with an error if it is not true.
8. The default model (`best_match`) is used. It can combine different
   models for different variables (see section 2.2).

## 5. Limits

- Each call to `open_meteo_wind` sends 25 points to Open-Meteo. The free
  API counts each point as one request, and permits 10,000 requests
  each day (5,000 each hour, 600 each minute). For a full route, the
  module will need a cache, or one stencil for many points of the route.
- Open-Meteo forecasts, not measurements. The "past" values are the
  model values for those times, not observations.
- In flat terrain (for example Copenhagen) the elevation step has
  almost no effect.
- The module gives the wind at a fixed point. It does not yet calculate
  the headwind along a route. For the power model (`vind.power`), the
  headwind is `w = u cos(d_wind - d_travel)`, where `d_travel` is the
  direction of travel (clockwise from north). The wind direction is the
  direction the wind comes from, so a wind from the direction of travel
  gives `w = u` (a headwind). This is future work.
- A cyclist is at approximately 1 m above the ground. The default
  height is 10 m, the standard height for wind measurements. Use the
  argument `height` to change it.

## 6. References

- Open-Meteo forecast API documentation:
  https://open-meteo.com/en/docs
- Open-Meteo elevation API documentation (Copernicus DEM GLO-90):
  https://open-meteo.com/en/docs/elevation-api
- Open-Meteo terms and API limits: https://open-meteo.com/en/terms
- Power-law wind profile: E. W. Peterson, J. P. Hennessey (1978). On the
  use of power laws for estimates of wind power potential. Journal of
  Applied Meteorology 17:390-394.
  doi:10.1175/1520-0450(1978)017<0390:OTUOPL>2.0.CO;2
- Logarithmic wind profile and roughness length: R. B. Stull (1988).
  An Introduction to Boundary Layer Meteorology. Kluwer. Chapter 9.
- Delaunay triangulation and barycentric coordinates:
  `scipy.spatial.Delaunay`,
  https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.Delaunay.html
- Mean of angles as unit vectors: N. I. Fisher (1993). Statistical
  Analysis of Circular Data. Cambridge University Press.
- Wind direction convention: World Meteorological Organization (2018).
  Guide to Instruments and Methods of Observation (WMO-No. 8), Volume I,
  Chapter 5 (measurement of surface wind).
