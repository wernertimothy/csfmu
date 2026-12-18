"""Tests of the van_der_pol model when it is stiff: mu = 1000.

    dx1/dt = x2,  dx2/dt = mu*(1 - x1^2)*x2 - x1,  y1 = x1,  y2 = x2

For mu = 1000 slow phases, in which x1 creeps from +-2 to +-1, alternate with
fast jumps to -+2. The period is 1614.40 (SciPy's Radau at rtol = 1e-9; the
asymptotic estimate is (3 - 2*ln 2)*mu = 1613.7). On the slow branches the
Jacobian has the eigenvalue mu*(1 - x1^2), about -3000 at x1 = 2, so an
explicit method would need steps below about 1e-3; the model is integrated
with ROS34PW2 and maxStepSize = 1. That it needs fewer than 1e4 steps per
period is checked in tests/unit/test_simulation_stiff.c; here the FMU
reports the cost of its steps in logStatistics.
"""

import itertools
import math

from fmpy.fmi2 import fmi2OK

from tests.fmu_helpers import advance, initialize, logged_counts, set_debug_logging

MU = 1000.0
PERIOD = 1614.40

# Communication step: maxStepSize, so the error estimate sets the steps
STEP_SIZE = 1.0
STOP_TIME = 5000.0  # about three periods


def upward_zero_crossings(new_fmu, vr) -> list[float]:
    """Simulate with mu = 1000; return the times at which y1 crosses 0 upward.

    The crossing is interpolated linearly between the communication points;
    y1 crosses 0 during a fast jump, which lasts far less than a step.
    """
    fmu = new_fmu("mu_1000")
    fmu.setReal([vr("mu")], [MU])
    initialize(fmu)

    crossings = []
    previous = fmu.getReal([vr("y1")])[0]
    for k in range(round(STOP_TIME / STEP_SIZE)):
        fmu.doStep(
            currentCommunicationPoint=k * STEP_SIZE, communicationStepSize=STEP_SIZE
        )
        current = fmu.getReal([vr("y1")])[0]
        assert math.isfinite(current)
        if previous < 0.0 <= current:
            fraction = previous / (previous - current)
            crossings.append((k + fraction) * STEP_SIZE)
        previous = current
    return crossings


def test_period_for_mu_1000(new_fmu, vr) -> None:
    """The period is within 0.5 % of 1614.40."""
    crossings = upward_zero_crossings(new_fmu, vr)
    periods = [later - earlier for earlier, later in itertools.pairwise(crossings)]

    assert len(periods) >= 2
    for period in periods:
        assert abs(period - PERIOD) <= 0.005 * PERIOD, f"period {period}"


def test_four_evaluations_per_step(new_fmu, vr) -> None:
    """ROS34PW2 with the model's Jacobian and zeroTimeDerivative: 4 evaluations per step.

    A step evaluates the state equation at its start and in 3 stages per
    attempt, so the evaluations are 4 per step and 3 per rejected attempt,
    plus one in the first step for the starting step size. Measured over 0 to
    3000 s: 6527 steps, 25 rejected, 4.0116 evaluations per step.
    """
    log = []
    fmu = new_fmu(log=log)
    assert set_debug_logging(fmu, [], logging_on=False) == fmi2OK
    assert set_debug_logging(fmu, ["logStatistics"]) == fmi2OK
    fmu.setReal([vr("mu")], [MU])
    initialize(fmu)
    log.clear()

    advance(fmu, 3000.0, step_size=STEP_SIZE)

    counts = [counts for _, counts in logged_counts(log)]
    assert len(counts) == 3000
    steps = sum(c["steps"] for c in counts)
    rejected = sum(c["rejectedSteps"] for c in counts)
    evaluations = sum(c["derivatives"] for c in counts)
    assert evaluations == 4 * steps + 3 * rejected + 1, (steps, rejected, evaluations)
    assert 4.0 <= evaluations / steps <= 4.02, (steps, rejected, evaluations)
