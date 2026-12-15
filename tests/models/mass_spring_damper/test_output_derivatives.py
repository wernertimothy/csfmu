"""Tests of fmi2GetRealOutputDerivatives with the mass_spring_damper model.

The outputs are the states, so their first time derivatives are the state
derivatives:

    d(x)/dt = v,  d(v)/dt = (u - k*x - d*v) / m

checked against the analytic step response (see test_step_response.py) and
at the start time. Every call follows the call sequence of FMI 2.0.5,
section 4.2.4: after fmi2ExitInitializationMode or fmi2DoStep, without a set
in between.
"""

import pytest

from tests.models.mass_spring_damper.test_step_response import exact

# Forward differences of outputs that are linear in the states: rounding
# (measured at most 2.1e-9)
TOLERANCE = 1e-7


def test_derivatives_follow_the_step_response(new_fmu, vr) -> None:
    """With m = k = d = 1 and u = 1: d(x)/dt = v, d(v)/dt = 1 - x - v."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.setReal([vr("u")], [1.0])
    fmu.exitInitializationMode()

    step_size = 0.05
    for n in range(1, 101):
        fmu.doStep(
            currentCommunicationPoint=(n - 1) * step_size,
            communicationStepSize=step_size,
        )
        t = n * step_size
        x, v = exact(t)
        dx, dv = fmu.getRealOutputDerivatives([vr("x"), vr("v")], [1, 1])
        assert dx == pytest.approx(v, abs=TOLERANCE), f"d(x)/dt at t = {t}"
        assert dv == pytest.approx(1.0 - x - v, abs=TOLERANCE), f"d(v)/dt at t = {t}"


def test_derivatives_at_the_start_time(new_fmu, vr) -> None:
    """After fmi2ExitInitializationMode, at x = 0.5, v = 0.25 and u = 2:
    d(x)/dt = 0.25, d(v)/dt = 2 - 0.5 - 0.25 = 1.25."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.setReal([vr("state_x"), vr("state_v"), vr("u")], [0.5, 0.25, 2.0])
    fmu.exitInitializationMode()

    dx, dv = fmu.getRealOutputDerivatives([vr("x"), vr("v")], [1, 1])

    assert dx == pytest.approx(0.25, abs=TOLERANCE)
    assert dv == pytest.approx(1.25, abs=TOLERANCE)
