# vind

Compute the wind along a cycling route and the delay it causes the rider.

Planned components:

1. **Cycling power model** — Dahmen et al. (2011) ✅
2. Route, buildings and elevation from OpenStreetMap
3. Weather from Open-Meteo

## Power model

`vind.power` implements the road-cycling model from:

> T. Dahmen, R. Byshko, D. Saupe, M. Röder, S. Mantler (2011).
> *Validation of a model and a simulator for road cycling on real tracks.*
> Sports Engineering 14:95–110. doi:10.1007/s12283-011-0076-1

Force balance at the rear wheel (Eq. 3):

```
m g dh/dx + ½ c_d ρ A v_air|v_air| + (β₀ + β₁ v) + μ m g + (m + I_w/r_w²) dv/dt = η P / v
```

The paper ignores ambient wind (`v_air = v`). Here `v_air = v + w`, where `w`
is the headwind component (negative for a tailwind). With `w = 0` this is
exactly the paper's model. Default parameters are taken from Table 1 of the paper.

```python
from vind import CyclistParameters, pedal_power, steady_state_speed, simulate

rider = CyclistParameters(mass_cyclist=70.0)

pedal_power(rider, speed=10.0, gradient=0.03, headwind=3.0)   # W
steady_state_speed(rider, power=200.0, gradient=0.05)          # m/s

# Integrate the equation of motion over 10 km at 200 W into a 5 m/s headwind
res = simulate(rider, 200.0, headwind=5.0, initial_speed=8.0, distance_end=10_000)
res.finish_time  # s
```

`gradient`, `headwind`, `power` and `air_density` can also be functions of
distance/time when passed to `simulate`.

## Development

```bash
python -m venv .venv && .venv/bin/pip install -e '.[dev]'
.venv/bin/pytest
```
