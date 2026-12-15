"""Tests of the directional derivatives of the pi_controller model.

    e = r - y_m,  dx_I/dt = e,  u = Kp*e + Ki*x_I

After the initialization the derivatives of the outputs with respect to the
inputs are constant: du/dr = Kp, du/dy_m = -Kp, de/dr = 1, de/dy_m = -1. In
Initialization Mode the parameters and the state x_I (initial="exact") are
knowns too: du/dKp = e, du/dKi = x_I, du/dx_I = Ki.

The FMU computes them by forward differences. Their error is the rounding of
u divided by the increment of the known, sqrt(eps)*max(|known|, nominal).
Measured: exact after the initialization at the values of these tests;
6.0e-9 (du/dKp) and 1.2e-8 (du/dKi) in Initialization Mode, where u = 2.5
and the increment of Kp = 2 is 3e-8; 2.1e-7 with r up to 491 and u about
2800.
"""

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import advance

KP = 2.0
KI = 1.0
TOLERANCE = 1e-7


def derivative(fmu, vr, unknown: str, known: str) -> float:
    """d(unknown)/d(known), seed 1."""
    return fmu.getDirectionalDerivative([vr(unknown)], [vr(known)], [1.0])[0]


def test_outputs_follow_the_inputs_with_the_gain(initialized_fmu, vr) -> None:
    """du/dr = Kp and du/dy_m = -Kp at every communication point.

    Each derivative is asked after fmi2DoStep, before the next set (FMI 2.0.5,
    section 4.2.4).
    """
    fmu = initialized_fmu
    for k in range(10):
        fmu.doStep(currentCommunicationPoint=0.1 * k, communicationStepSize=0.1)

        assert derivative(fmu, vr, "u", "r") == pytest.approx(KP, abs=TOLERANCE)
        assert derivative(fmu, vr, "u", "y_m") == pytest.approx(-KP, abs=TOLERANCE)
        assert derivative(fmu, vr, "e", "r") == pytest.approx(1.0, abs=TOLERANCE)
        assert derivative(fmu, vr, "e", "y_m") == pytest.approx(-1.0, abs=TOLERANCE)

        fmu.setReal([vr("r"), vr("y_m")], [1.0 + 0.5 * k, 0.25 * k])


def test_equal_change_of_reference_and_measurement_leaves_the_outputs(
    initialized_fmu, vr
) -> None:
    """The direction (dr, dy_m) = (1, 1) keeps e, so u does not change."""
    fmu = initialized_fmu
    fmu.setReal([vr("r"), vr("y_m")], [1.5, 0.5])
    advance(fmu, 0.5, step_size=0.1)

    du, de = fmu.getDirectionalDerivative(
        [vr("u"), vr("e")], [vr("r"), vr("y_m")], [1.0, 1.0]
    )

    assert du == pytest.approx(0.0, abs=TOLERANCE)
    assert de == pytest.approx(0.0, abs=TOLERANCE)


def test_initialization_mode_differentiates_by_parameters_and_the_state(
    new_fmu, vr
) -> None:
    """du/dKp = e, du/dKi = x_I, du/dx_I = Ki at the values set there."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.setReal([vr("r"), vr("y_m"), vr("x_I")], [1.3, 0.4, 0.7])

    assert derivative(fmu, vr, "u", "Kp") == pytest.approx(1.3 - 0.4, abs=TOLERANCE)
    assert derivative(fmu, vr, "u", "Ki") == pytest.approx(0.7, abs=TOLERANCE)
    assert derivative(fmu, vr, "u", "x_I") == pytest.approx(KI, abs=TOLERANCE)
    assert derivative(fmu, vr, "u", "r") == pytest.approx(KP, abs=TOLERANCE)


def test_parameter_is_no_known_after_the_initialization(initialized_fmu, vr) -> None:
    """After the initialization the knowns are the inputs only (FMI 2.0.5,
    section 2.1.9)."""
    with pytest.raises(FMICallException):
        derivative(initialized_fmu, vr, "u", "Kp")


def test_state_is_no_unknown(initialized_fmu, vr) -> None:
    """The unknowns are the outputs (FMI 2.0.5, section 2.1.9)."""
    with pytest.raises(FMICallException):
        derivative(initialized_fmu, vr, "x_I", "r")
