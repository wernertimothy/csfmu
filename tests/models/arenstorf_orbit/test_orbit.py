"""Tests of the arenstorf_orbit model: one period of the Arenstorf orbit.

    x'' = x + 2*y' - mu'*(x + mu)/D1 - mu*(x - mu')/D2
    y'' = y - 2*x' - mu'*y/D1 - mu*y/D2

with D1 = ((x + mu)^2 + y^2)^(3/2), D2 = ((x - mu')^2 + y^2)^(3/2) and
mu' = 1 - mu. From its start values the satellite is back at its start after
the period T (Hairer, Norsett & Wanner, Solving ODEs I). It passes close to
the moon, where the steps must be short, and is slow far out, where they can
be long: the model is integrated with DORMAND_PRINCE_5, whose step size
follows the tolerance of fmi2SetupExperiment.

The orbit is very sensitive to errors, so the error after one period is far
above the tolerance; it shrinks with the tolerance. Measured in one
communication step over T: 1.8e-2 at tolerance 1e-6 (1286 evaluations of the
state equation) and 3.9e-6 at 1e-9 (4238 evaluations). For comparison,
RUNGE_KUTTA_4 with the same number of evaluations misses the start by 61 and
2.8.
"""

import math

from tests.fmu_helpers import initialize

PERIOD = 17.0652165601579625588917206249
START = {"x": 0.994, "y": 0.0, "vx": 0.0, "vy": -2.00158510637908252240537862224}


def distance_from_the_start(fmu, vr) -> float:
    """Euclidean distance of the state (position and velocity) from the start."""
    state = fmu.getReal([vr(name) for name in START])
    return math.dist(state, START.values())


def error_after_one_period(new_fmu, vr, tolerance: float, steps: int) -> float:
    """Simulate one period in equal communication steps; return the distance from the start."""
    fmu = initialize(
        new_fmu(f"tolerance_{tolerance}_steps_{steps}"), tolerance=tolerance
    )
    for k in range(steps):
        start = k * PERIOD / steps
        end = PERIOD if k == steps - 1 else (k + 1) * PERIOD / steps
        fmu.doStep(currentCommunicationPoint=start, communicationStepSize=end - start)
    return distance_from_the_start(fmu, vr)


def test_returns_to_its_start_after_one_period(new_fmu, vr) -> None:
    """In one communication step the error shrinks with the tolerance."""
    loose = error_after_one_period(new_fmu, vr, tolerance=1e-6, steps=1)
    tight = error_after_one_period(new_fmu, vr, tolerance=1e-9, steps=1)

    assert tight < 1e-3, f"error {tight} at tolerance 1e-9"
    assert tight < loose / 100.0, f"error {loose} at 1e-6, {tight} at 1e-9"


def test_returns_to_its_start_in_short_communication_steps(new_fmu, vr) -> None:
    """Communication steps cut the integration steps, but not the accuracy."""
    assert error_after_one_period(new_fmu, vr, tolerance=1e-9, steps=100) < 1e-3


def test_fmu_state_repeats_the_adaptive_steps(new_fmu, vr) -> None:
    """A restored FMU state continues with the same step sizes, bit for bit.

    The communication steps are longer than the integration steps, so the
    step-size guess of the integrator decides where the next step ends: it is
    part of the FMU state.
    """
    fmu = initialize(new_fmu(), tolerance=1e-8)
    quarter = PERIOD / 4.0
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=quarter)
    state = fmu.getFMUstate()

    names = list(START)
    fmu.doStep(currentCommunicationPoint=quarter, communicationStepSize=quarter)
    first = fmu.getReal([vr(name) for name in names])

    fmu.setFMUstate(state)
    fmu.doStep(currentCommunicationPoint=quarter, communicationStepSize=quarter)
    second = fmu.getReal([vr(name) for name in names])

    assert first == second
    fmu.freeFMUstate(state)
