"""Tests of the mode switches of the coulomb_oscillator model (state events).

    dx/dt = v,   m*dv/dt = -k*x - F_c*sign(v),   at rest while |k*x| <= F_c

Every slip phase is half a period of an oscillation around +-F_c/k, which
lasts pi*sqrt(m/k) = pi and ends at a turning point, closer to 0 by
2*F_c/k = 0.2 than the one before. From x0 = 1.05 at rest the turning
points are 1.05, -0.85, 0.65, -0.45, 0.25 and -0.05. At -0.05 the friction
holds the spring force (|k*x| <= F_c), so the mass sticks for good at
5*pi; no turning point lies on the boundary |k*x| = F_c.

The FMU finds the switches as state events of two indicators: the velocity
(with the sign of the slip mode) ends a slip phase, |k*x| - F_c ends
sticking. Integrated with DORMAND_PRINCE_5, its errors follow the tolerance.
"""

import math

import pytest

from tests.fmu_helpers import advance, initialize

# Start values of the model
M, K, F_C, X0 = 1.0, 1.0, 0.1, 1.05

SLIP_NEGATIVE, STICK, SLIP_POSITIVE = -1, 0, 1

HALF_PERIOD = math.pi * math.sqrt(M / K)
TURNING_POINTS = [1.05, -0.85, 0.65, -0.45, 0.25, -0.05]
STICK_TIME = 5 * HALF_PERIOD
STOP = 20.0

# Largest errors at the model's tolerance 1e-8 (DORMAND_PRINCE_5). Measured on
# Timo's Mac with communication steps of 0.1, 1 and 20: switch times 2.0e-9,
# 3.2e-9 and 3.3e-9, turning points 6.5e-9, 1.1e-8 and 1.1e-8, position and
# velocity at the communication points 6.5e-9, 1.1e-8 and 1.1e-8
TIME_TOLERANCE = 2e-8
POSITION_TOLERANCE = 6e-8


def exact(t: float) -> tuple[float, float]:
    """Position and velocity of the analytic solution from x0 at rest."""
    if t >= STICK_TIME:
        return TURNING_POINTS[-1], 0.0
    n = int(t // HALF_PERIOD)
    mode = SLIP_NEGATIVE if n % 2 == 0 else SLIP_POSITIVE
    center = -mode * F_C / K
    amplitude = TURNING_POINTS[n] - center
    s = (t - n * HALF_PERIOD) * math.sqrt(K / M)
    return center + amplitude * math.cos(s), -amplitude * math.sqrt(K / M) * math.sin(s)


def read_switches(fmu, vr) -> tuple[int, int, float, float]:
    mode, switches = fmu.getInteger([vr("mode"), vr("switches")])
    t_switch, x_switch = fmu.getReal([vr("t_switch"), vr("x_switch")])
    return mode, switches, t_switch, x_switch


def test_the_analytic_turning_points_lose_2_F_c_over_k_per_half_period() -> None:
    """The oracle itself: each turning point is the mirror of the one before around +-F_c/k."""
    for n in range(1, len(TURNING_POINTS)):
        center = F_C / K if n % 2 == 1 else -F_C / K
        assert TURNING_POINTS[n] == pytest.approx(
            2 * center - TURNING_POINTS[n - 1], abs=1e-15
        )
        assert abs(TURNING_POINTS[n]) == pytest.approx(
            abs(TURNING_POINTS[n - 1]) - 2 * F_C / K, abs=1e-15
        )
    assert all(abs(K * x) > F_C for x in TURNING_POINTS[:-1])
    assert abs(K * TURNING_POINTS[-1]) <= F_C


def test_the_mass_starts_slipping_towards_the_relaxed_spring(
    initialized_fmu, vr
) -> None:
    """At rest with |k*x0| > F_c, the initialization sets the mode to slipping with v < 0."""
    mode, switches, _, _ = read_switches(initialized_fmu, vr)
    assert (mode, switches) == (SLIP_NEGATIVE, 0)


@pytest.mark.parametrize("step", [0.1, 1.0, STOP])
def test_switch_times_and_turning_points_match_the_analytic_ones(
    new_fmu, vr, step: float
) -> None:
    """Every half period ends at n*pi at the n-th turning point; the last switch sticks the mass."""
    fmu = initialize(new_fmu())
    observed = set()

    for k in range(round(STOP / step)):
        fmu.doStep(currentCommunicationPoint=k * step, communicationStepSize=step)
        mode, switches, t_switch, x_switch = read_switches(fmu, vr)
        if switches > 0:
            assert t_switch == pytest.approx(switches * HALF_PERIOD, abs=TIME_TOLERANCE)
            assert x_switch == pytest.approx(
                TURNING_POINTS[switches], abs=POSITION_TOLERANCE
            )
            observed.add(switches)

    assert (mode, switches) == (STICK, 5)
    assert observed == ({1, 2, 3, 4, 5} if step < HALF_PERIOD else {5})


@pytest.mark.parametrize("step", [0.1, 1.0])
def test_position_and_velocity_follow_the_analytic_solution(
    new_fmu, vr, step: float
) -> None:
    fmu = initialize(new_fmu())

    for k in range(round(STOP / step)):
        fmu.doStep(currentCommunicationPoint=k * step, communicationStepSize=step)
        t = (k + 1) * step
        x, v = fmu.getReal([vr("position"), vr("velocity")])
        x_exact, v_exact = exact(t)
        assert x == pytest.approx(x_exact, abs=POSITION_TOLERANCE), f"t = {t}"
        assert v == pytest.approx(v_exact, abs=POSITION_TOLERANCE), f"t = {t}"


def test_the_mass_sticks_for_good_in_the_stop_band(initialized_fmu, vr) -> None:
    """After 5*pi the mass stays at -0.05 with v = 0, and no further switch happens."""
    fmu = initialized_fmu

    advance(fmu, 100.0, step_size=0.5)

    mode, switches, t_switch, _ = read_switches(fmu, vr)
    x, v = fmu.getReal([vr("position"), vr("velocity")])
    assert (mode, switches) == (STICK, 5)
    assert t_switch == pytest.approx(STICK_TIME, abs=TIME_TOLERANCE)
    assert x == pytest.approx(TURNING_POINTS[-1], abs=POSITION_TOLERANCE)
    assert v == 0.0
    assert abs(K * x) <= F_C


def test_errors_follow_the_tolerance(new_fmu, vr) -> None:
    """One communication step over all switches: the error of the stuck position shrinks with the tolerance.

    Measured on Timo's Mac: 1.1e-6 at the tolerance 1e-6, 1.1e-10 at 1e-10.
    """
    errors = {}
    for tolerance in (1e-6, 1e-10):
        fmu = initialize(new_fmu(), tolerance=tolerance)
        fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STOP)
        x = fmu.getReal([vr("position")])[0]
        errors[tolerance] = abs(x - TURNING_POINTS[-1])
        fmu.terminate()

    assert errors[1e-10] < 6e-10
    assert errors[1e-10] < errors[1e-6] / 100


def test_a_lower_friction_releases_the_stuck_mass_at_the_next_step(
    initialized_fmu, vr
) -> None:
    """Lowering F_c below |k*x| moves the stick indicator across its zero between two steps.

    The next step processes the state event at its start: the mass slips with
    v > 0 around -F_c/k = -0.02, reaches its turning point 0.01 half a period
    later and sticks there, since |k*0.01| <= 0.02.
    """
    fmu = initialized_fmu
    release = advance(fmu, 17.0, step_size=0.1)

    fmu.setReal([vr("F_c")], [0.02])
    fmu.doStep(currentCommunicationPoint=release, communicationStepSize=0.1)

    mode, switches, t_switch, x_switch = read_switches(fmu, vr)
    assert (mode, switches) == (SLIP_POSITIVE, 6)
    assert t_switch == release
    assert x_switch == pytest.approx(TURNING_POINTS[-1], abs=POSITION_TOLERANCE)

    advance(fmu, 5.0, step_size=0.1, start=release + 0.1)

    mode, switches, t_switch, x_switch = read_switches(fmu, vr)
    assert (mode, switches) == (STICK, 7)
    assert t_switch == pytest.approx(release + HALF_PERIOD, abs=TIME_TOLERANCE)
    assert x_switch == pytest.approx(0.01, abs=POSITION_TOLERANCE)


def test_a_mass_at_rest_in_the_stop_band_never_moves(new_fmu, vr) -> None:
    """|k*x0| <= F_c at rest: the initialization sets the mode to sticking."""
    fmu = new_fmu()
    fmu.setReal([vr("x")], [0.05])
    initialize(fmu)

    advance(fmu, 5.0, step_size=0.5)

    mode, switches, _, _ = read_switches(fmu, vr)
    assert (mode, switches) == (STICK, 0)
    assert fmu.getReal([vr("position"), vr("velocity")]) == [0.05, 0.0]
