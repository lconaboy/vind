# vind

vind calculates the wind speed along a cycling route. It also calculates the delay that the wind causes for the cyclist.

## Components

The project has three components:

1. Cycling power model (Dahmen et al., 2011). Status: complete.
2. Roads, buildings and elevation from OpenStreetMap. Status: not started.
3. Weather data from Open-Meteo. Status: not started.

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
