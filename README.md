# vind

vind calculates the wind speed along a cycling route. It also calculates the delay that the wind causes for the cyclist.

## Components

The project has three components:

1. Cycling power model (Dahmen et al., 2011). Status: complete.
2. Route and elevation. Status: complete.
3. Buildings from OpenStreetMap. Status: urban wind model (method B) complete.
4. Weather data from Open-Meteo. Status: wind at a point and along a route is complete. It is used in the travel time with `--wind`.

## Quick start

To calculate the time to ride a route at 200 W, do these steps:

1. Install the project (see [Development](#development)).
2. Run this command:

   ```bash
   uv run vind time route.gpx --power 200 --mass 70
   ```

The output is as follows:

```
Distance:  4.60 km
Climb:     212 m
Descent:   12 m
Power:     200 W
Time:      0:18:09
Speed:     15.2 km/h (average)
```

The default bicycle is the road bike of the power model (racing position). For a classic Dutch city bike (Gazelle Classic, Nexus 3 hub in gear 2, upright position), add `--bike city`:

```bash
uv run vind time route.gpx --power 100 --mass 70 --bike city
```

The options `--bike-mass`, `--cd`, `--area` and `--crr` change single values of the preset. See [doc/bike_presets.md](doc/bike_presets.md) for the values and their sources.

To see how the wind changes the journey time over the next hours, use `vind forecast`. It calculates the journey time for departures every 5 minutes (`--step`) for the next 2 hours (`--hours`), and plots in the terminal the change of the journey time against leaving now (or at `--start`), in red where the journey is longer and in green where it is shorter:

```bash
uv run vind forecast route.gpx --power 100 --mass 70 --bike city
```

```
No wind:   0:17:17
Now:       Thu 18:15 UTC  0:18:54 (wind +0:01:37)
Fastest:   Thu 18:15 UTC  0:18:54 (wind +0:01:37, +0:00:00 against now)
Slowest:   Thu 20:15 UTC  0:20:14 (wind +0:02:57, +0:01:20 against now)

          Journey time change due to wind, vs leaving now [min]         
    ┌──────────────────────────────────────────────────────────────────┐
+1.5┤                                                                  │
    │                                                 ⣀⣀⡠⠤⠤⠤⠒⠒⠒⠒⠒⠒⠊⠉⠉⠉⠁│
  +1┤                                         ⢀⣀⠤⠤⠒⠒⠉⠉                 │
    │                                   ⣀⡠⠤⠒⠊⠉⠁                        │
+0.5┤                            ⣀⣀⠤⠔⠒⠊⠉                               │
    │                  ⣀⣀⣀⡠⠤⠤⠒⠒⠉⠉                                      │
  +0┤⠐⠒⠒⠒⠒⠒⠒⠒⠒⠒⠒⠒⠒⠒⠉⠉⠉⠉                                                │
    └────────┬───────────────┬────────────────┬───────────────┬────────┘
           18:30           19:00            19:30           20:00       
                             departure (UTC)
```

Without wind, the journey time does not depend on the departure time, so the change is only due to the wind. With `-o forecast.csv` the command also writes each departure, its journey time, the wind delay and the change to a CSV file. `--no-plot` gives only the summary, and `--width` and `--height` set the size of the plot. The plot uses [plotext](https://github.com/piccolomo/plotext).

To write the profile (distance, position, elevation, gradient, time and speed) to a CSV file, add `-o profile.csv`. To see all the options, run `uv run vind time --help`.

To include the wind, add `--wind`, and optionally the start time of the ride:

```bash
uv run vind time route.gpx --power 200 --mass 70 --wind --start 2026-12-10T08:00
```

The start time is local time if it has no time zone. The default is now. The wind comes from the Open-Meteo forecast (up to about 9 days ahead, or some days in the past), and the buildings and land cover from OpenStreetMap. The output then also shows the wind at 80 m at the start, the mean headwind at the cyclist, and the time without wind. With `-o`, the CSV file also contains the headwind and the speed factor `K` at each point. See [Wind along a route](#wind-along-a-route).

## Power model

The module `vind.power` uses the road cycling model from this paper:

> T. Dahmen, R. Byshko, D. Saupe, M. Röder, S. Mantler (2011).
> Validation of a model and a simulator for road cycling on real tracks.
> Sports Engineering 14:95-110. doi:10.1007/s12283-011-0076-1

### Equation

The model is a balance of forces at the rear wheel (Equation 3 in the paper):

```
m g dh/dx + 1/2 c_d rho A v_air |v_air| + (beta_0 + beta_1 v) + mu m g + (m + I_w / r_w^2) dv/dt = eta P / v
```

| Symbol | Meaning | Unit | Default value |
|---|---|---|---|
| `m` | Total mass (cyclist and bicycle) | kg | cyclist mass + 10.6 |
| `g` | Gravitational acceleration | m/s^2 | 9.81 |
| `dh/dx` | Road gradient | - | - |
| `c_d` | Drag coefficient | - | 0.7 |
| `rho` | Air density | kg/m^3 | 1.2 |
| `A` | Frontal area | m^2 | 0.4 |
| `v` | Ground speed | m/s | - |
| `v_air` | Air speed relative to the cyclist | m/s | - |
| `beta_0` | Bearing friction, constant part | N | 0.091 |
| `beta_1` | Bearing friction, speed part | N s/m | 0.0087 |
| `mu` | Rolling friction factor | - | 0.004 |
| `I_w` | Moment of inertia of the wheels | kg m^2 | 0.28 |
| `r_w` | Wheel radius | m | 2.105 / (2 pi) |
| `eta` | Chain efficiency | - | 0.975 |
| `P` | Pedal power | W | - |

The default values come from Table 1 of the paper. You must supply the mass of the cyclist.

### Wind

The paper does not include wind. In the paper, `v_air = v`.

In this project, `v_air = v + w`. The value `w` is the headwind component. A tailwind has a negative value of `w`. When `w = 0`, the equation is the same as the equation in the paper.

### Functions

| Function | Purpose |
|---|---|
| `pedal_power` | Calculates the pedal power for a given speed, gradient, acceleration and wind. |
| `steady_state_speed` | Calculates the constant speed for a given power, gradient and wind. |
| `simulate` | Solves the equation of motion for a given power. It gives the distance and the speed as functions of time. |
| `resistance_forces` | Gives each force in the equation. |

The function `simulate` accepts constant values or functions for power, gradient, headwind and air density.

### Example

```python
from vind import CyclistParameters, pedal_power, steady_state_speed, simulate

rider = CyclistParameters(mass_cyclist=70.0)

# Pedal power in W at 10 m/s, on a 3 % gradient, into a 3 m/s headwind.
pedal_power(rider, speed=10.0, gradient=0.03, headwind=3.0)

# Constant speed in m/s at 200 W on a 5 % gradient.
steady_state_speed(rider, power=200.0, gradient=0.05)

# Time in s to ride 10 km at 200 W into a 5 m/s headwind.
result = simulate(rider, 200.0, headwind=5.0, initial_speed=8.0, distance_end=10_000)
result.finish_time
```

### Limits

- The model uses `dh/dx` for the gradient. It does not use the sine or the cosine of the slope angle. The error is small for road gradients.
- The term `eta P / v` has no limit when `v` is 0. Thus, `simulate` uses a minimum speed of 0.5 m/s in this term. You can change this value with the argument `min_speed`.

## Route and elevation

The route component calculates the time to ride a route on the roads and cycle paths of OpenStreetMap. It has these steps:

1. Read the route from a GPX file (`vind.gpx`). The file can contain a track, a route or waypoints.
2. Download the cycling network around the route from OpenStreetMap (`vind.network`).
3. Match the route to the network (`vind.matching`).
4. Get the elevation along the matched route (`vind.elevation`), and calculate the gradient (`vind.route`).
5. Solve the power model along the route to get the time (`vind.route.travel_time`).

```python
from vind import CyclistParameters
from vind.route import profile_from_gpx, travel_time

profile = profile_from_gpx("route.gpx")
result = travel_time(profile, CyclistParameters(mass_cyclist=70.0), power=200.0)
result.time  # s
```

### Cycling network

The module downloads the network from the Overpass API with osmnx. The network contains all roads and paths that a bicycle can use. It also contains footways where cycling is permitted (`bicycle=yes`, `designated` or `permissive`). osmnx does not include these footways in its own bicycle network.

On one-way streets, cycling in the opposite direction is permitted only if the street has the tag `oneway:bicycle=no` or `cycleway=opposite*`. osmnx ignores these tags, so `vind.network` adds the reverse edges.

The first download for an area can take some minutes, because the public Overpass server is slow. The module keeps the data in `~/.cache/vind/osmnx`. The next download for the same area is fast.

#### Local OSM data

You can use a downloaded OSM extract instead of the Overpass API. Put a `.osm.pbf` file (for example `denmark-latest.osm.pbf` from [Geofabrik](https://download.geofabrik.de/)) in a directory, and set the environment variable `OSM_DATA_DIR` to that directory:

```bash
export OSM_DATA_DIR=~/osm_data
uv run vind time route.gpx --power 200 --mass 70 --wind
```

If `OSM_DATA_DIR` is set, vind reads the street network, the buildings and the land cover from the newest `*.osm.pbf` file in it, with [pyrosm](https://github.com/pyrosm/pyrosm) (module `vind.osm_local`), and does not use Overpass. The route must be in the extract. The first read of an area crops it from the extract (about 40 s for Denmark, with less than 300 MB of memory) and keeps the crop in `~/.cache/vind/osm`; the next reads of the same area take a few seconds. The street network is built from the same Overpass filters and with the same osmnx steps as the online download, so the graph is the same.

#### Overpass

The public Overpass server bans addresses that send too many queries or retry too fast. Thus, all Overpass queries go through `vind.overpass`, which follows the rules of the [Overpass guide on IP bans](https://overpass.ch/guides/overpass-api-ip-banned):

- It sends one query at a time, with a `User-Agent` that names vind, and keeps all results in the cache.
- It reads the status page before each query, and waits for a free slot.
- It retries only the answers 429, 502, 503 and 504, after 30 s, 60 s and 120 s (or the `Retry-After` time), and then stops.
- It does not retry a bad query (400).
- If the server cannot be reached, or says that the address is banned or blocked (406), it stops at once and sends no more queries for one hour, also in later runs. To try earlier, delete `~/.cache/vind/osmnx/overpass_unavailable.json`.

### Map matching

The matcher finds the path on the network that agrees best with the points of the route. It is a hidden Markov model, after Newson and Krumm (2009):

- Each point has candidate positions on the nearby edges.
- A candidate near the point has a high probability.
- A move between two candidates has a high probability if it agrees with the movement of the points and does not make a detour.
- The Viterbi algorithm finds the most probable sequence of candidates.

The matcher accepts dense GPS tracks with noise, and sparse waypoints. For sparse waypoints, the result is the shortest path through the waypoints.

On test routes of 2.5 km to 4.6 km in Bath, the error in the length of the matched route was less than 35 m. The test routes had GPS noise of 8 m.

### Elevation

OpenStreetMap does not contain usable elevation data. Thus, the module gets the terrain elevation from the [Open-Meteo elevation API](https://open-meteo.com/en/docs/elevation-api). The API uses the Copernicus DEM GLO-90 terrain model, which has a resolution of 90 m.

On bridges and in tunnels, the road is not at the level of the terrain. On these parts of the route, the module interpolates the elevation linearly between the two ends.

The module smooths the elevation with a Gaussian filter (standard deviation 50 m) before it calculates the gradient.

### Limits of the travel time

- The power is constant along the full route.
- The model does not include stops, traffic or corners.
- On descents, the speed can become high. Use `--max-speed` (or `max_speed`) to set a maximum speed. Above this speed, the cyclist brakes.
- Without `--wind`, the model does not include wind.

## Wind

The module `vind.wind` gets the wind from the [Open-Meteo forecast API](https://open-meteo.com/en/docs). The data has 15-minute steps (`minutely_15`). It contains the wind speed and the wind direction at 10 m and 80 m above the ground, and the wind gusts at 10 m. The data can start some days in the past and continue some days into the future.

In Central Europe and North America, some weather models give data every 15 minutes. In other regions, Open-Meteo interpolates hourly data.

```python
from vind.elevation import open_meteo_elevation
from vind.wind import open_meteo_wind

lat, lon = 55.6615555, 12.6075816
elevation = open_meteo_elevation([lat], [lon])[0]
wind = open_meteo_wind(lat, lon, elevation, past_minutely_15=96, forecast_minutely_15=192)
wind.time, wind.speed, wind.direction, wind.gusts  # UTC, m/s, degrees (from), m/s
```

To plot the wind at a point, run this command:

```bash
uv run python scripts/plot_wind.py --lat 55.6615555 --lon 12.6075816 -o wind.png
```

### Interpolation

Open-Meteo does not interpolate in space. It gives the values of one grid cell of the weather model. The centre of the cell can be some kilometres from the point. The `elevation` parameter of Open-Meteo changes the temperature, but it does not change the wind. Thus, `vind.wind` does these steps:

1. **Latitude and longitude.** The module requests 25 points: the target, and rings at 1 km, 3 km and 9 km around it. Each point gives the nearest grid cell (`cell_selection=nearest`). The module interpolates linearly in the triangle of cells that contains the target. If no triangle contains the target, the module uses the nearest cell.
2. **Elevation.** Each grid cell has a ground height (the mean height of the terrain in the cell). For each cell, the module calculates the wind at the altitude of the target (terrain elevation plus height above the ground). Thus, on a hill above the mean terrain of the cell, the wind comes from higher in the wind profile. The wind profile is a power law, `u(h) = u_10 (h / 10 m)^alpha`. The exponent `alpha` comes from the speeds at 10 m and 80 m. The limits of `alpha` are 0 and 0.6. The limits of the height are 1 m and 200 m.

The module interpolates the speed and the gusts as numbers. It interpolates the direction as a vector, weighted by the speed. Thus, 350 degrees and 10 degrees give 0 degrees.

### Urban wind

The module `vind.urban_wind` calculates the wind at the cyclist (1.2 m above the ground) from the wind at 80 m. It includes the effects of buildings and open terrain: shelter behind buildings, channelling along streets, and the change of direction in streets. It uses the buildings and the land cover from OpenStreetMap (`vind.buildings`).

The roughness of the buildings comes from the model of Bottema (1997). For each point and each wind direction, the module calculates a speed factor `K` and a direction change `D`. Then `u_rider = K u_80m` and `theta_rider = theta_80m + D`.

```bash
uv run python scripts/plot_urban_wind.py --lat 55.6615555 --lon 12.6075816 -o urban_wind.png
```

The method, its assumptions and the parts that must be checked are in [doc/urban_wind.md](doc/urban_wind.md). Some parameters are estimates and the model is not validated yet. The wind below the roofs uses measured ratios from Eliasson et al. (2006) and Nakamura and Oke (1988) (see sections 13.6 and 13.10 of the doc).

### Wind along a route

The module `vind.route_wind` gives the headwind along a route as a function of distance and time:

1. It calculates `K` and `D` at each point of the profile. The direction of travel is used as the direction of the street.
2. It gets the Open-Meteo wind at 80 m for the time of the ride, at the middle point of the route.
3. It calculates the headwind `w = K u_80m cos(theta_80m + D - theta_travel)` at each point and each 15-minute step, and smooths it along the route (25 m).
4. `RouteWind.headwind(t, x)` interpolates the headwind. `travel_time` accepts it as `headwind`.

```python
from datetime import datetime, timezone
from vind import CyclistParameters
from vind.route import profile_from_gpx, travel_time
from vind.route_wind import route_wind

profile = profile_from_gpx("route.gpx")
start = datetime(2026, 12, 10, 8, 0, tzinfo=timezone.utc)
wind = route_wind(profile.lat, profile.lon, profile.distance, start)
result = travel_time(profile, CyclistParameters(mass_cyclist=70.0), power=200.0, headwind=wind.headwind)
```

Limits: one reference wind for the full route; the wind model is not validated in streets (see below).

### Validation

`scripts/validate_dmi.py` compares the model with DMI weather stations near Copenhagen. Above open terrain, the model is correct within about 5 % on average. The model is not validated in streets yet. See [doc/validation.md](doc/validation.md).

### Limits of the wind

- The gusts at heights other than 10 m use the same factor as the speed. This is an approximation.
- The free Open-Meteo API counts each point as one request. Each call to `open_meteo_wind` uses 25 points. The free API permits 10,000 requests each day.

## Development

This project uses [uv](https://docs.astral.sh/uv/) for package management.

To install the project and run the tests, do these steps:

1. Install uv.
2. Install the dependencies:

   ```bash
   uv sync
   ```

3. Run the tests:

   ```bash
   uv run pytest
   ```
