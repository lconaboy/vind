import math

import numpy as np
import pytest

from vind.power import (
    CyclistParameters,
    pedal_power,
    resistance_forces,
    simulate,
    steady_state_speed,
)

RIDER = CyclistParameters(mass_cyclist=70.0)


def test_defaults_match_table_1():
    assert RIDER.mass == pytest.approx(80.6)
    assert RIDER.wheel_radius == pytest.approx(2.105 / (2 * math.pi))
    assert RIDER.drag_area == pytest.approx(0.28)
    # I_w / r_w^2 adds ~2.5 kg of equivalent inertial mass.
    assert RIDER.effective_mass - RIDER.mass == pytest.approx(
        0.28 / (2.105 / (2 * math.pi)) ** 2
    )


def test_flat_power_by_hand():
    v = 10.0
    f = resistance_forces(RIDER, v)
    assert f.air == pytest.approx(0.5 * 0.7 * 1.2 * 0.4 * v**2)  # 16.8 N
    assert f.bearing == pytest.approx(0.091 + 0.0087 * v)
    assert f.rolling == pytest.approx(0.004 * 80.6 * 9.81)
    assert f.potential == 0 and f.kinetic == 0
    expected = (16.8 + 0.178 + 0.004 * 80.6 * 9.81) * v / 0.975
    assert pedal_power(RIDER, v) == pytest.approx(expected)


def test_climb_and_acceleration_terms():
    f = resistance_forces(RIDER, 5.0, gradient=0.08, acceleration=0.2)
    assert f.potential == pytest.approx(80.6 * 9.81 * 0.08)
    assert f.kinetic == pytest.approx(RIDER.effective_mass * 0.2)


def test_wind_relative_air_speed():
    still = resistance_forces(RIDER, 8.0).air
    head = resistance_forces(RIDER, 8.0, headwind=4.0).air
    assert head == pytest.approx(still * (12 / 8) ** 2)
    # Tailwind equal to riding speed: no drag.
    assert resistance_forces(RIDER, 8.0, headwind=-8.0).air == pytest.approx(0.0)
    # Tailwind faster than rider pushes them forward.
    assert resistance_forces(RIDER, 8.0, headwind=-10.0).air < 0


def test_vectorised_inputs():
    v = np.array([5.0, 10.0, 15.0])
    p = pedal_power(RIDER, v, gradient=np.array([0.0, 0.02, -0.02]))
    assert p.shape == (3,)
    for i in range(3):
        assert p[i] == pytest.approx(
            pedal_power(RIDER, v[i], gradient=[0.0, 0.02, -0.02][i])
        )


@pytest.mark.parametrize("power", [50.0, 200.0, 400.0])
@pytest.mark.parametrize("gradient", [-0.05, 0.0, 0.08])
@pytest.mark.parametrize("headwind", [-5.0, 0.0, 6.0])
def test_steady_state_inverts_pedal_power(power, gradient, headwind):
    v = steady_state_speed(RIDER, power, gradient, headwind)
    assert v > 0
    assert pedal_power(RIDER, v, gradient, headwind=headwind) == pytest.approx(power)


def test_coasting():
    assert steady_state_speed(RIDER, 0.0, gradient=0.0) == 0.0
    v = steady_state_speed(RIDER, 0.0, gradient=-0.06)
    assert v > 10
    assert resistance_forces(RIDER, v, gradient=-0.06).total == pytest.approx(0.0, abs=1e-8)


def test_negative_power_rejected():
    with pytest.raises(ValueError):
        steady_state_speed(RIDER, -10.0)


def test_simulation_converges_to_steady_state():
    res = simulate(RIDER, 250.0, gradient=0.03, headwind=2.0, initial_speed=2.0, t_max=600)
    v_ss = steady_state_speed(RIDER, 250.0, 0.03, 2.0)
    assert res.speed[-1] == pytest.approx(v_ss, rel=1e-4)
    assert res.finish_time is None


def test_simulation_finish_time_and_power_consistency():
    # Time-varying power and gradient, then recover power from the trajectory
    # using the inverse model: both uses of the model must agree.
    def power(t):
        return 200.0 + 50.0 * math.sin(t / 20.0)

    def gradient(x):
        return 0.04 * math.sin(x / 300.0)

    res = simulate(
        RIDER, power, gradient=gradient, initial_speed=8.0,
        distance_end=2000.0, max_step=1.0, rtol=1e-9, atol=1e-9,
    )
    assert res.finish_time is not None
    assert res.distance[-1] == pytest.approx(2000.0)

    t, x, v = res.time, res.distance, res.speed
    a = np.gradient(v, t)
    grad = np.array([gradient(xi) for xi in x])
    p_model = pedal_power(RIDER, v, grad, a)
    p_true = np.array([power(ti) for ti in t])
    # Interior points (finite-difference acceleration is least accurate at ends).
    assert np.allclose(p_model[2:-2], p_true[2:-2], rtol=1e-2)


def test_headwind_causes_delay():
    calm = simulate(RIDER, 200.0, initial_speed=8.0, distance_end=10_000)
    windy = simulate(RIDER, 200.0, headwind=5.0, initial_speed=8.0, distance_end=10_000)
    assert windy.finish_time > calm.finish_time


def test_invalid_parameters():
    with pytest.raises(ValueError):
        CyclistParameters(mass_cyclist=0)
    with pytest.raises(ValueError):
        CyclistParameters(mass_cyclist=70, chain_efficiency=1.2)


def test_bike_presets():
    from vind.power import BIKE_PRESETS, cyclist_parameters

    road = cyclist_parameters(70.0)
    assert road == CyclistParameters(mass_cyclist=70.0)
    city = cyclist_parameters(70.0, "city")
    assert city.mass_bicycle == 22.0 and city.chain_efficiency == 0.955
    assert city.drag_area == pytest.approx(0.6)
    assert cyclist_parameters(70.0, "city", mass_bicycle=20.0).mass_bicycle == 20.0
    assert set(BIKE_PRESETS) == {"road", "city"}
    with pytest.raises(ValueError, match="unknown bike"):
        cyclist_parameters(70.0, "tandem")
    # On the flat at 100 W, the city bike is slower.
    assert steady_state_speed(city, 100.0) < 0.8 * steady_state_speed(road, 100.0)
