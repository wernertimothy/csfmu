"""Tests of fmi2GetRealOutputDerivatives with the forced_pt1 model.

    tau * dx/dt = -x + k*u + a*sin(omega*t),  y = x,  excitation = a*sin(omega*t)

The excitation depends on the time only, y on the state only:

    d(excitation)/dt = a*omega*cos(omega*t)
    d(y)/dt = (-y + k*u + a*sin(omega*t)) / tau

Every call follows the call sequence of FMI 2.0.5, section 4.2.4: after
fmi2DoStep, without a set in between.
"""

import math

import pytest

from tests.fmu_helpers import initialize
from tests.models.forced_pt1.test_time import parameters

# The forward difference in time of a*sin(omega*t) has the truncation error
# a*omega^2*|sin(omega*t)|*dt/2, with the increment dt = sqrt(eps*max(|t|, 1)):
# up to 4.2e-7 up to t = 2 (measured at most 3.9e-7), up to 9.3e-6 at t = 1000
# (measured at most 9.3e-6)
EXCITATION_TOLERANCE = 1.5e-6
LATE_EXCITATION_TOLERANCE = 5e-5

# d(y)/dt of the state alone: the rounding of x + dx*f over the increment dx,
# at most about 4e-9 * |d(y)/dt| (measured at most 3.6e-15)
STATE_TOLERANCE = 1e-7


def derivatives_along_a_run(fmu, vr, start: float, steps: int) -> list:
    """(t, y, d(excitation)/dt, d(y)/dt) after every communication step of 0.05 s."""
    step_size = 0.05
    rows = []
    for n in range(steps):
        fmu.doStep(
            currentCommunicationPoint=start + n * step_size,
            communicationStepSize=step_size,
        )
        t = start + (n + 1) * step_size
        y = fmu.getReal([vr("y")])[0]
        de, dy = fmu.getRealOutputDerivatives([vr("excitation"), vr("y")], [1, 1])
        rows.append((t, y, de, dy))
    return rows


def test_excitation_has_the_derivative_of_the_sine(initialized_fmu, vr) -> None:
    p = parameters(initialized_fmu, vr)

    for t, _, de, _ in derivatives_along_a_run(initialized_fmu, vr, 0.0, 40):
        expected = p["a"] * p["omega"] * math.cos(p["omega"] * t)
        assert de == pytest.approx(expected, abs=EXCITATION_TOLERANCE), f"at t = {t}"


def test_excitation_has_the_derivative_of_the_sine_at_a_late_time(new_fmu, vr) -> None:
    """The increment in time grows with sqrt(t), so the difference stays
    accurate where the time itself is large."""
    fmu = initialize(new_fmu(), startTime=1000.0)
    p = parameters(fmu, vr)

    for t, _, de, _ in derivatives_along_a_run(fmu, vr, 1000.0, 40):
        expected = p["a"] * p["omega"] * math.cos(p["omega"] * t)
        assert de == pytest.approx(expected, abs=LATE_EXCITATION_TOLERANCE), (
            f"at t = {t}"
        )


def test_output_of_the_state_has_the_state_equation(new_fmu, vr) -> None:
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.setReal([vr("u")], [0.3])
    fmu.exitInitializationMode()
    p = parameters(fmu, vr)

    for t, y, _, dy in derivatives_along_a_run(fmu, vr, 0.0, 40):
        expected = (-y + p["k"] * 0.3 + p["a"] * math.sin(p["omega"] * t)) / p["tau"]
        assert dy == pytest.approx(expected, abs=STATE_TOLERANCE), f"at t = {t}"


def test_derivative_of_an_input_leaves_outputs_without_feedthrough(new_fmu, vr) -> None:
    """Neither y = x nor the excitation reads u, so a derivative of u set
    between steps (a get after a set, outside the call sequence of FMI
    2.0.5, section 4.2.4) leaves their derivatives bit for bit."""
    fmu = initialize(new_fmu())
    fmu.setReal([vr("u")], [1.0])
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.05)
    outputs = [vr("excitation"), vr("y")]
    without = fmu.getRealOutputDerivatives(outputs, [1, 1])

    fmu.setRealInputDerivatives([vr("u")], [1], [3.0])

    assert fmu.getRealOutputDerivatives(outputs, [1, 1]) == without
