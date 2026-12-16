"""Tests of the interpolated inputs (fmi2SetRealInputDerivatives) with pi_controller.

    e = r - y_m,  dx_I/dt = e,  u = Kp*e + Ki*x_I

With the derivatives dr and dy_m set, a step moves both inputs linearly
from their values, so e moves with de = dr - dy_m, and x_I, the integral of
a linear e, follows exactly with RK4:

    x_I(t_k + h) = x_I + e_k*h + de*h^2/2

The outputs depend on the inputs directly: at the end of the step they show
the inputs there, while the inputs read the values set. Their time
derivatives contain the part of the moving inputs while derivatives are set:

    d(e)/dt = de,  d(u)/dt = Kp*de + Ki*e
"""

import pytest

from tests.fmu_helpers import initialize

KP = 2.0
KI = 1.0
STEP = 0.1
TOLERANCE = 1e-12

# Forward differences of the outputs: about 1e-8 relative
SLOPE_TOLERANCE = 1e-7


def set_inputs(fmu, vr, r: float, y_m: float, dr: float, dy_m: float) -> None:
    fmu.setReal([vr("r"), vr("y_m")], [r, y_m])
    fmu.setRealInputDerivatives([vr("r"), vr("y_m")], [1, 1], [dr, dy_m])


def test_outputs_after_the_step_see_the_interpolated_inputs(
    initialized_fmu, vr
) -> None:
    """r = 1 + 2*t and y_m = 0.25 + 0.5*t over the step from 0 to 0.1:
    e(0.1) = 1.2 - 0.3 = 0.9, x_I(0.1) = 0.75*0.1 + 1.5*0.1^2/2 = 0.0825."""
    fmu = initialized_fmu
    set_inputs(fmu, vr, 1.0, 0.25, 2.0, 0.5)

    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STEP)

    x_i = 0.75 * STEP + 1.5 * STEP**2 / 2
    u, e = fmu.getReal([vr("u"), vr("e")])
    assert e == pytest.approx(0.9, abs=TOLERANCE)
    assert u == pytest.approx(KP * 0.9 + KI * x_i, abs=TOLERANCE)
    assert fmu.getReal([vr("r"), vr("y_m")]) == [1.0, 0.25]


def test_output_derivatives_contain_the_part_of_the_moving_inputs(new_fmu, vr) -> None:
    """Derivatives set between steps, then the derivatives of the outputs
    asked for before the step: outside the call sequence of FMI 2.0.5,
    section 4.2.4 (a get after a set in Step Complete, without fmi2DoStep in
    between), which csfmu answers for the inputs and derivatives that are
    set."""
    fmu = initialize(new_fmu())
    fmu.setReal([vr("r"), vr("y_m")], [1.0, 0.25])
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STEP)
    e = fmu.getReal([vr("e")])[0]

    fmu.setRealInputDerivatives([vr("r"), vr("y_m")], [1, 1], [2.0, 0.5])
    du, de = fmu.getRealOutputDerivatives([vr("u"), vr("e")], [1, 1])

    assert de == pytest.approx(1.5, rel=SLOPE_TOLERANCE)
    assert du == pytest.approx(KP * 1.5 + KI * e, rel=SLOPE_TOLERANCE)


def test_output_derivatives_after_the_step_hold_the_inputs_as_set(
    initialized_fmu, vr
) -> None:
    """In the standard's call sequence the derivatives of the outputs come
    after fmi2DoStep, when the input derivatives are 0 again: d(e)/dt = 0.

    They belong to the variables as they read: the inputs as set (r = 1,
    y_m = 0.25), so d(u)/dt = Ki*(r - y_m) = 0.75, while the outputs show
    the inputs at the end of the step (e = 0.9)."""
    fmu = initialized_fmu
    set_inputs(fmu, vr, 1.0, 0.25, 2.0, 0.5)
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STEP)

    du, de = fmu.getRealOutputDerivatives([vr("u"), vr("e")], [1, 1])

    assert de == pytest.approx(0.0, abs=SLOPE_TOLERANCE)
    assert du == pytest.approx(KI * (1.0 - 0.25), rel=SLOPE_TOLERANCE)
    assert fmu.getReal([vr("e")])[0] == pytest.approx(0.9, abs=TOLERANCE)
