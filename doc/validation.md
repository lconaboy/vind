# Validation of the wind model

This note describes how the wind model (`vind.wind`, `vind.urban_wind`)
is validated, and gives the results. Section 14 of
[urban_wind.md](urban_wind.md) lists the parts of the model that must be
checked; this note is about checks against measurements.

There are three levels of validation:

| Level | What it tests | Status |
|---|---|---|
| 1. Weather stations (DMI) | The reference wind (Open-Meteo, 80 m) and the profile down to the anemometer height, above open terrain, sea and suburbs. | **Done** (section 1). |
| 2. Street measurements | The wind at the cyclist height in streets (canyon ratios, sheltered ratio, direction). | **Not done.** Needs field work (section 2). |
| 3. Ride times | The full chain: wind, power model, route. | **Not done.** Needs rides on windy days (section 3). The wind is now in `travel_time` (`vind time --wind`). |

## 1. Weather stations (DMI)

**Method.** `scripts/validate_dmi.py` compares hourly means of the
measured wind at three DMI stations (open data API, 10-minute means at the
anemometer height) with two models, for the 30 days to 2026-12-09 22 UTC
(about 720 hours):

- **vind**: the Open-Meteo wind at 80 m (`open_meteo_reference_wind`)
  multiplied by `K` of `transfer_function` at the station, with the
  anemometer height as the "rider height". The buildings and the land
  cover come from OSM. This tests the reference wind and the profile part
  of the model. It does **not** test the street part (canyons), because
  the stations are not in streets.
- **Open-Meteo**: the interpolated Open-Meteo 10 m wind (`open_meteo_wind`,
  with its power law to the anemometer height). This is the baseline.

The "past" Open-Meteo values are model values, not observations.

| Station | Surroundings | Anemometer |
|---|---|---|
| 06180 Copenhagen Airport (Kastrup) | Airport (grass, runways), sea to the east and south | 10 m |
| 06181 Jægersborg | Suburbs, parks and forest, north of Copenhagen | 10 m |
| 06183 Drogden Fyr | Lighthouse in the sea | 22.4 m |

**Results** (after the change of the height rules, see below):

| Station | Mean obs [m/s] | Model | Mean / obs | Bias [m/s] | RMSE [m/s] | r |
|---|---|---|---|---|---|---|
| Kastrup | 5.04 | vind | 1.03 | +0.17 | 1.08 | 0.86 |
| | | Open-Meteo | 0.97 | -0.16 | 1.02 | 0.88 |
| Jægersborg | 2.91 | vind | 1.23 | +0.66 | 1.89 | 0.45 |
| | | Open-Meteo | 1.39 | +1.14 | 1.41 | 0.86 |
| Drogden | 8.17 | vind | 0.91 | -0.74 | 1.44 | 0.92 |
| | | Open-Meteo | 0.96 | -0.30 | 1.14 | 0.94 |

![Validation against DMI stations](img/validation_dmi_2026-12-09.png)

**Kastrup (open terrain).** The model chain (80 m reference, `z0` of 0.04
to 0.06 m from OSM, logarithmic profile to 10 m) agrees with the
measurements: mean ratio 1.03, about as good as the Open-Meteo 10 m wind.
By direction, the ratio is 0.81 to 0.95 for winds from the sea (north to
south-east) and 1.05 to 1.20 for winds from the land and the city (south
to north-west). A probable reason: the upwind wedge is only 500 m long, so
the smooth sea and the rough city further upwind are not included.

**Drogden (sea).** The OSM download failed for this station (section
1.1), so `z0` = 0.0002 m (sea) was used with no buildings. The model is 9 %
low (Open-Meteo 4 %). The neutral logarithmic profile gives `u(22.4 m) /
u(80 m)` = 0.90; the measurements suggest approximately 0.99. In winter
the sea is warmer than the air, and the unstable stratification reduces the
shear; the model assumes neutral stability (urban_wind.md, section 9).

**Jægersborg (suburbs and forest).** Both models are too high on average
(vind 1.23, Open-Meteo 1.39), and the vind wind depends too much on the
direction (correlation 0.45 against 0.86 for Open-Meteo):

- From the south (behind a group of small buildings), the ratio is 0.47
  to 0.73: the model gives too much shelter.
- From the north, east and west, the ratio is 1.46 to 1.97, and Open-Meteo
  is also too high (1.21 to 1.85). The station is more sheltered than
  both models assume. The probable reason is trees: the station is near
  the forests of Jægersborg, and the model does not treat trees as
  obstacles (only forest polygons as land cover with `z0` = 1 m).

**Change made because of this validation.** In the first run, the
Jægersborg results from the south were much worse (ratio 0.29 to 0.62, `K`
down to 0.13, correlation 0.36). The cause: no building near the station
has a height in OSM, so all had the default of 10 m, and a shed of 35 m^2,
13 m south of the station, put the station in its wake (`x/h` = 1.3). 220
of the 582 buildings in 600 m are smaller than 60 m^2 and are tagged only
`building=yes`. The height rules were changed (`vind.buildings`):
footprint less than 60 m^2: 3 m; with no neighbours with heights,
footprint less than 300 m^2: 6 m; else 10 m. The first run:

| Station | Model | Mean / obs | RMSE [m/s] | r |
|---|---|---|---|---|
| Jægersborg (first run) | vind | 1.16 | 2.06 | 0.36 |
| Jægersborg (after the change) | vind | 1.23 | 1.89 | 0.45 |

The mean ratio is worse after the change because the underestimate from
the south no longer cancels the overestimate from the other directions.

**Conclusions.**

1. Above open terrain, the chain from the 80 m reference wind to the
   anemometer height is correct within about 5 % on average. The
   reference wind of Open-Meteo is therefore a usable input.
2. Over the sea, the neutral profile gives too much shear (9 % low).
3. In a suburban and forested area, the model is not good: trees are
   missing, and the shelter from small buildings is too strong (the wake
   rule uses the single nearest upwind building).
4. These stations do not test the street part of the model. That needs
   the measurements of section 2.

**Possible improvements found** (not done): trees as obstacles (from OSM
`natural=wood`, `landuse=forest`, `natural=tree_row`, or the Danish
elevation model); a longer upwind fetch or a second, longer wedge for the
roughness; a wake rule that uses the frontal width of the upwind
buildings, not only the nearest one; a stability correction from the ratio
of the Open-Meteo winds at 80 m and 10 m.

### 1.1 OSM access

During this validation, the public Overpass server (overpass-api.de)
answered "Your queries are permanently banned from overpass-api.de" and
refused some connections; other downloads in the same hour succeeded.
The download for Drogden failed, and the script used the standard `z0` of
the station (`Station.standard_z0`). For regular use, the OSM data should
come from a source that allows it: a regional extract (for example from
Geofabrik) read locally, or an own Overpass server.

**Change made (2026-12-10):** if the environment variable `OSM_DATA_DIR`
is set, vind reads the OSM data from a local `.osm.pbf` extract with
pyrosm (`vind.osm_local`). Checked against the Overpass responses in the
osmnx cache: the buildings (750, same total area), the land cover (44
polygons, same area), the building heights (same sources) and the street
network (45 nodes, 100 edges, same length) around the Copenhagen test
point are the same.

**Change made (2026-12-10):** the old code retried a refused connection
three times after 5 to 20 s, which is what a banned client must not do.
All Overpass queries now go through `vind.overpass`, which follows the
rules of https://overpass.ch/guides/overpass-api-ip-banned: retries only
for 429, 502, 503 and 504 (30 s, doubled, 4 attempts, or `Retry-After`);
no retry for 400; stop at once and wait one hour (also in later runs) if
the server cannot be reached, the status page says "banned", or the server
answers 406; one query at a time; a `User-Agent` that names vind; the
status page is read before each query for a free slot. It replaces the
request function of osmnx (which retried 429, 502 and 504 forever after
55 s).


## 2. Street measurements (procedure, not done)

The aim is to measure `K` (wind at the cyclist height / reference wind)
and the direction in streets, and to compare them with
`vind.urban_wind.transfer_function`.

**Equipment.** A portable ultrasonic anemometer (2-D is sufficient) on a
pole or tripod at 1.2 m, with a compass or an orientation mark, and a
logger (1 Hz or faster). A cheaper option is a handheld cup or vane
anemometer, read each 10 s; the direction then comes from a wind vane or a
ribbon.

**Sites.** Select 6 to 10 points with a range of geometry:

- open ground (park or square, more than 15 building heights from
  buildings): checks the open-terrain profile;
- wide streets (`H/W` < 0.3), medium streets (`H/W` 0.3 to 0.7) and narrow
  streets (`H/W` > 1), in at least two directions relative to the wind;
- points behind large buildings, not in a canyon (sheltered ratio).

Measure `H` and `W` at each site (a laser distance meter is sufficient),
because the OSM heights are not reliable.

**Conditions.** Days with a steady wind of more than 4 m/s at 80 m
(Open-Meteo), with an overcast sky or a wind of more than 6 m/s
(near-neutral stability), and no rain. Measure at each site for at least
10 minutes, and return to the first site at the end to check that the
reference wind did not change much.

**Analysis.** For each 10-minute period: mean speed and mean direction
(unit vectors) at the site; the reference wind of Open-Meteo at 80 m for
the same period (`open_meteo_reference_wind`), or better, a fixed
anemometer on a roof near the sites, scaled to 80 m with the logarithmic
profile. Compare the measured ratio with `K` and the measured direction
with `theta_ref + D`. Group the results by `H/W` and by the angle between
the wind and the street.

**What the results can change:** `canyon_ratios`, `sheltered_ratio`,
`canyon_cross_direction_factor`, the wake distances, and the limits
`isolated_aspect` and `skimming_aspect` of `UrbanWindParameters`.

## 3. Ride times (procedure, not done)

The aim is to test whether the wind model improves the predicted ride
times. Use `vind time ROUTE.gpx --power P --mass M --wind --start TIME`,
and the same command without `--wind`.

- Ride the same route (a loop with sections in several directions, or the
  same route in the two directions) on days with different winds,
  with a power meter, at a steady power.
- Record GPS, time and power (for example a FIT file).
- For each ride, compare the measured time with the predicted time with
  the measured mean power, with and without wind. For a loop, compare the
  times of the sections.
- Success: the error with wind is smaller than the error without wind,
  mainly on windy days.

A difference of the ride times between the two directions of the same
route, on the same day, is a direct measure of the effect of the wind,
and it does not depend much on the parameters of the cyclist.
