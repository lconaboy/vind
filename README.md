# `vind`

vind calculates the wind speed along a cycling route. It also
calculates the delay that the wind causes for the cyclist. This README
is an abbreviated version of the one found at
[doc/README.md](doc/README.md).

## Quickstart

### Installation 

This project uses [uv](https://docs.astral.sh/uv/) for package
management. To install the project and run the tests, do these steps:

1. Install uv.
2. Install the dependencies:

   ```bash
   uv sync
   ```

3. Run the tests:

   ```bash
   uv run pytest
   ```

Then, the `vind` scripts can be run as, e.g.,

```bash
uv run vind time
```

### Data

`vind` relies on data from external sources. These can be fetched via
an API, but rate limits and connections can make this tricky. 

#### OpenStreetMap 

It is most efficient to download OpenStreetMap data for the region of
interest beforehand. For Denmark, the denmark-latest.osm.pbf file can
be obtained from
[Geofabrik](https://download.geofabrik.de/europe/denmark). The
environment variable OSM_DATA_DIR should contain the path to this
data. If this environment variable is not set, `vind` will obtain data
via the Overpass API.

### Forecast

A forecast for the extra journey time due to wind conditions can be
made by passing a GPX and come command line flags. For a typical
journey in Copenhagen, one can run:

```bash
uv run vind forecast route.gpx --power 100 --mass 70 --bike city
```

and will obtain output like:

![forecast](doc/img/forecast_crawl_2026-12-10.png)

An example GPX file is provided in tests/data/crawl.gpx.

## TODO

This project is a work-in-progress, and there are many things things
still to be done:

- use DHM data for the elevation, as the coarseness of the current
  Open-Meteo model causes problems along the route (e.g. crawl.gpx
  should not include 55 m of elevation!)
  - should this come from Dataforsyningen or Datafodeleren?!
- verify GPX/OSM relationship
- refine the model of wind along a route (e.g. between buildings),
  using some approximation of CFD simulations
- more efficient loading/caching of data
- compare wind forecast with actual data
