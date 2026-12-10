"""Road cycling power model of Dahmen et al. (2011).

Reference
---------
T. Dahmen, R. Byshko, D. Saupe, M. Röder, S. Mantler (2011).
"Validation of a model and a simulator for road cycling on real tracks".
Sports Engineering 14:95-110. doi:10.1007/s12283-011-0076-1

The model (their Eq. 3, building on Martin et al. 1998) balances the
resistance forces at the contact patch of the rear wheel against the
pedalling force, discounted by the chain efficiency eta::

    m g dh/dx                     (F_pot,  potential energy)
  + 1/2 c_d rho A v^2             (F_air,  aerodynamic drag)
  + (beta_0 + beta_1 v)           (F_bear, wheel-bearing friction)
  + mu m g                        (F_roll, rolling resistance)
  + (m + I_w / r_w^2) dv/dt       (F_kin,  kinetic energy incl. wheels)
  = eta P_ped / v

The paper neglects ambient wind. Because this project is about wind, the
aerodynamic term is generalised to use the air speed relative to the rider,
``v_air = v + w`` where ``w`` is the headwind component (negative for a
tailwind)::

    F_air = 1/2 c_d rho A v_air |v_air|

which reduces exactly to the paper's term for ``w = 0`` and correctly
becomes a propulsive force when a tailwind exceeds the riding speed.

Two uses of the model are provided, mirroring Sect. 1.3 of the paper:

1. :func:`pedal_power` - given speed/acceleration, compute the pedalling
   power (inverse problem).
2. :func:`simulate` - given pedalling power, integrate the equation of
   motion to obtain distance and speed over time (forward problem). For the
   special case of constant conditions, :func:`steady_state_speed` solves
   for the equilibrium speed directly.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

GRAVITY = 9.81
"""Gravitational acceleration g [m/s^2] (Table 1)."""

AIR_DENSITY = 1.2
"""Default air density rho [kg/m^3] (Table 1)."""


@dataclass(frozen=True)
class CyclistParameters:
    """Physical parameters of rider and bicycle.

    Defaults are the values in Table 1 of Dahmen et al. (2011). The rider's
    mass has no sensible default and must be supplied.
    """

    mass_cyclist: float
    """Rider mass m_c [kg]."""
    mass_bicycle: float = 10.6
    """Bicycle mass m_b [kg]."""
    drag_coefficient: float = 0.7
    """Aerodynamic drag coefficient c_d [-]."""
    frontal_area: float = 0.4
    """Cross-sectional (frontal) area A [m^2]."""
    rolling_resistance: float = 0.004
    """Rolling friction factor mu [-] (asphalt)."""
    bearing_b0: float = 0.091
    """Constant wheel-bearing friction beta_0 [N]."""
    bearing_b1: float = 0.0087
    """Speed-proportional wheel-bearing friction beta_1 [N s/m]."""
    wheel_inertia: float = 0.28
    """Combined moment of inertia of the wheels I_w [kg m^2]."""
    wheel_circumference: float = 2.105
    """Wheel circumference c_w [m]."""
    chain_efficiency: float = 0.975
    """Drive-chain efficiency eta [-]."""
    gravity: float = GRAVITY
    """Gravitational acceleration g [m/s^2]."""

    def __post_init__(self) -> None:
        if self.mass_cyclist <= 0 or self.mass_bicycle < 0:
            raise ValueError("masses must be positive")
        if not 0 < self.chain_efficiency <= 1:
            raise ValueError("chain_efficiency must be in (0, 1]")
        if self.wheel_circumference <= 0:
            raise ValueError("wheel_circumference must be positive")

    @property
    def mass(self) -> float:
        """Total mass m = m_c + m_b [kg]."""
        return self.mass_cyclist + self.mass_bicycle

    @property
    def wheel_radius(self) -> float:
        """Wheel radius r_w = c_w / (2 pi) [m]."""
        return self.wheel_circumference / (2 * math.pi)

    @property
    def effective_mass(self) -> float:
        """Inertial mass m + I_w / r_w^2 [kg] used in the kinetic term."""
        return self.mass + self.wheel_inertia / self.wheel_radius**2

    @property
    def drag_area(self) -> float:
        """Drag area c_d A [m^2]."""
        return self.drag_coefficient * self.frontal_area


BIKE_PRESETS: dict[str, dict[str, float]] = {
    "road": {},
    "city": {
        # Classic Dutch city bike: Gazelle Classic, Shimano Nexus 3 hub in
        # gear 2 (direct drive), upright position. Sources and the parts that
        # are estimates: doc/bike_presets.md.
        "mass_bicycle": 22.0,
        "drag_coefficient": 1.0,
        "frontal_area": 0.6,
        "rolling_resistance": 0.007,
        "wheel_inertia": 0.40,
        "wheel_circumference": 2.25,
        "chain_efficiency": 0.955,
    },
}
"""Parameters of bicycle types, as changes to the defaults of
:class:`CyclistParameters`. ``road`` is the road bike of Dahmen et al.
(2011) (the defaults). ``city`` is a classic Dutch city bike (Gazelle
Classic, Nexus 3 hub in gear 2); see ``doc/bike_presets.md``."""


def cyclist_parameters(mass_cyclist: float, bike: str = "road", **changes: float) -> CyclistParameters:
    """:class:`CyclistParameters` for a bicycle type of :data:`BIKE_PRESETS`.

    ``changes`` replace single values of the preset, for example
    ``cyclist_parameters(70, "city", mass_bicycle=20)``.
    """
    if bike not in BIKE_PRESETS:
        raise ValueError(f"unknown bike {bike!r}; known: {', '.join(BIKE_PRESETS)}")
    return CyclistParameters(mass_cyclist=mass_cyclist, **{**BIKE_PRESETS[bike], **changes})


@dataclass(frozen=True)
class ResistanceForces:
    """Individual terms of the force balance (Eq. 3), in newtons.

    Each term is a float or a numpy array, depending on which inputs it
    depends on; :attr:`total` broadcasts them together.
    """

    potential: np.ndarray | float
    air: np.ndarray | float
    bearing: np.ndarray | float
    rolling: np.ndarray | float
    kinetic: np.ndarray | float

    @property
    def total(self) -> np.ndarray | float:
        """Sum of all terms, equal to eta F_ped at the wheel."""
        return self.potential + self.air + self.bearing + self.rolling + self.kinetic


def _as_output(x: np.ndarray) -> np.ndarray | float:
    return float(x) if np.ndim(x) == 0 else x


def resistance_forces(
    params: CyclistParameters,
    speed: ArrayLike,
    gradient: ArrayLike = 0.0,
    acceleration: ArrayLike = 0.0,
    headwind: ArrayLike = 0.0,
    air_density: ArrayLike = AIR_DENSITY,
) -> ResistanceForces:
    """Evaluate each term on the left-hand side of Eq. (3).

    Parameters
    ----------
    params:
        Rider and bicycle parameters.
    speed:
        Ground speed v [m/s].
    gradient:
        Road gradient dh/dx [-] (e.g. 0.05 for a 5 % climb).
    acceleration:
        dv/dt [m/s^2].
    headwind:
        Wind component opposing the direction of travel [m/s]; negative
        values are tailwinds. Zero reproduces the paper exactly.
    air_density:
        rho [kg/m^3].

    All array arguments are broadcast against each other.
    """
    v = np.asarray(speed, dtype=float)
    v_air = v + np.asarray(headwind, dtype=float)
    m, g = params.mass, params.gravity
    return ResistanceForces(
        potential=_as_output(m * g * np.asarray(gradient, dtype=float)),
        air=_as_output(0.5 * params.drag_area * np.asarray(air_density, dtype=float) * v_air * np.abs(v_air)),
        bearing=_as_output(params.bearing_b0 + params.bearing_b1 * v),
        rolling=_as_output(params.rolling_resistance * m * g),
        kinetic=_as_output(params.effective_mass * np.asarray(acceleration, dtype=float)),
    )


def pedal_power(
    params: CyclistParameters,
    speed: ArrayLike,
    gradient: ArrayLike = 0.0,
    acceleration: ArrayLike = 0.0,
    headwind: ArrayLike = 0.0,
    air_density: ArrayLike = AIR_DENSITY,
) -> np.ndarray | float:
    """Pedalling power P_ped [W] needed for the given motion (Eq. 5).

    ``P_ped = f(x, v, a) * v / eta``. The result is negative when the
    resistance forces sum to a net propulsion (e.g. descending), i.e. the
    rider would have to brake to hold the given speed/acceleration.
    """
    forces = resistance_forces(params, speed, gradient, acceleration, headwind, air_density)
    p = np.asarray(forces.total) * np.asarray(speed, dtype=float) / params.chain_efficiency
    return _as_output(p)


def steady_state_speed(
    params: CyclistParameters,
    power: float,
    gradient: float = 0.0,
    headwind: float = 0.0,
    air_density: float = AIR_DENSITY,
) -> float:
    """Constant speed [m/s] reached for constant power and conditions.

    Solves Eq. (5) with dv/dt = 0. For ``power > 0`` the solution is unique.
    For ``power == 0`` (coasting) this returns the terminal speed on a
    descent where gravity (or a tailwind) overcomes the resistances, and 0
    otherwise.
    """
    if power < 0:
        raise ValueError("power must be non-negative")

    def net_force(v: float) -> float:
        return resistance_forces(params, v, gradient, 0.0, headwind, air_density).total

    target = params.chain_efficiency * power
    if target == 0:
        if net_force(0.0) >= 0:
            return 0.0

        def residual(v: float) -> float:
            return net_force(v)
    else:

        def residual(v: float) -> float:
            return net_force(v) * v - target

    # residual(0) < 0 in both branches; the resistance grows ~v^2 so expand
    # the bracket until it changes sign.
    upper = 10.0
    while residual(upper) <= 0:
        upper *= 2
        if upper > 1e4:
            raise RuntimeError("could not bracket steady-state speed")
    return brentq(residual, 0.0, upper, xtol=1e-10)


@dataclass(frozen=True)
class SimulationResult:
    """Output of :func:`simulate`."""

    time: np.ndarray
    """Time samples t [s]."""
    distance: np.ndarray
    """Distance travelled x(t) [m]."""
    speed: np.ndarray
    """Ground speed v(t) [m/s]."""
    finish_time: float | None
    """Time at which ``distance_end`` was reached, if it was."""


def _as_callable(value: float | Callable, nargs: int) -> Callable:
    if callable(value):
        return value
    const = float(value)
    return (lambda _a: const) if nargs == 1 else (lambda _a, _b: const)


def simulate(
    params: CyclistParameters,
    power: float | Callable[[float], float],
    *,
    gradient: float | Callable[[float], float] = 0.0,
    headwind: float | Callable[[float, float], float] = 0.0,
    air_density: float | Callable[[float, float], float] = AIR_DENSITY,
    initial_speed: float = 1.0,
    distance_end: float | None = None,
    t_max: float = 36_000.0,
    min_speed: float = 0.5,
    max_speed: float | None = None,
    braking_time: float = 1.0,
    max_step: float = np.inf,
    rtol: float = 1e-6,
    atol: float = 1e-8,
) -> SimulationResult:
    """Integrate the equation of motion for a prescribed pedalling power.

    This is the paper's second use of the model: Eq. (5) is resolved for
    x(t) given P_ped(t), via ``m_eff dv/dt = eta P_ped / v - F_res(x, v)``,
    using an adaptive Runge-Kutta (RK45) solver - the same method as
    MATLAB's ``ode45`` used by the authors.

    Parameters
    ----------
    power:
        Constant power [W] or a function ``power(t)``.
    gradient:
        Constant gradient or a function ``gradient(x)`` of distance.
    headwind:
        Constant headwind [m/s] or a function ``headwind(t, x)``.
    air_density:
        Constant rho or a function ``air_density(t, x)``.
    initial_speed:
        v(0) [m/s]; must be positive.
    distance_end:
        Stop when this distance [m] is reached (e.g. the route length).
    t_max:
        Hard limit on the integration time [s].
    min_speed:
        The propulsive force eta P / v is singular at v = 0. It is evaluated
        with ``max(v, min_speed)``, which caps the force a rider can exert
        when nearly stationary (equivalent to a maximum pedal force).
    max_speed:
        If set, the rider brakes so as not to go faster than this [m/s]
        (e.g. on descents). The paper does not model braking. Here the
        acceleration is limited to ``(max_speed - v) / braking_time``, which
        keeps the speed at or below ``max_speed`` and is continuous in v.
    braking_time:
        Time constant of the speed limit [s].
    max_step:
        Maximum solver step [s]. Set this smaller than the length scale of
        abrupt changes in power or gradient so they are not stepped over.
    """
    if initial_speed <= 0:
        raise ValueError("initial_speed must be positive")
    if min_speed <= 0:
        raise ValueError("min_speed must be positive")
    if max_speed is not None and max_speed <= 0:
        raise ValueError("max_speed must be positive")
    if braking_time <= 0:
        raise ValueError("braking_time must be positive")

    power_fn = _as_callable(power, 1)
    gradient_fn = _as_callable(gradient, 1)
    headwind_fn = _as_callable(headwind, 2)
    density_fn = _as_callable(air_density, 2)
    eta, m_eff = params.chain_efficiency, params.effective_mass

    def rhs(t: float, y: np.ndarray) -> list[float]:
        x, v = y
        forces = resistance_forces(
            params, v, gradient_fn(x), 0.0, headwind_fn(t, x), density_fn(t, x)
        )
        drive = eta * power_fn(t) / max(v, min_speed)
        acceleration = (drive - forces.total) / m_eff
        if max_speed is not None:
            acceleration = min(acceleration, (max_speed - v) / braking_time)
        return [v, acceleration]

    events = []
    if distance_end is not None:

        def finished(t: float, y: np.ndarray) -> float:
            return y[0] - distance_end

        finished.terminal = True
        finished.direction = 1
        events.append(finished)

    sol = solve_ivp(
        rhs,
        (0.0, t_max),
        [0.0, initial_speed],
        method="RK45",
        events=events or None,
        dense_output=False,
        max_step=max_step,
        rtol=rtol,
        atol=atol,
    )
    if not sol.success:
        raise RuntimeError(f"integration failed: {sol.message}")

    finish_time = None
    if distance_end is not None and len(sol.t_events[0]):
        finish_time = float(sol.t_events[0][0])
    return SimulationResult(
        time=sol.t, distance=sol.y[0], speed=sol.y[1], finish_time=finish_time
    )
