"""Tests of the interpolated input (fmi2SetRealInputDerivatives) with first_order.

    tau * dx/dt = -x + k*u,  y = x

A master sets a ramp u = r*t at every communication point t_k as its value
u_k = r*t_k and its first derivative du_k = r. The FMU moves u linearly over
the step, u(t) = u_k + du_k*(t - t_k) (FMI 2.0.5, section 4.2.1: "Inputs and
their derivatives are set with respect to the beginning of a communication
time step"), which is the ramp itself. So the output follows the response
to the ramp from x(0) = 0,

    y(t) = k*r*(t - tau + tau*exp(-t/tau)),

up to the error of explicit Euler in sub-steps of 1 ms, and the FMU repeats
the Euler recursion with the interpolated input to rounding. A master that
sets only the values holds u over each step (zero-order hold): the input
lags by half a step on average, and so does the output, by about k*r*h/2.
"""

import math

import pytest

from tests.fmu_helpers import initialize

STEP = 0.01
MAX_STEP_SIZE = (
    1e-3  # the model's maxStepSize: 10 Euler sub-steps per communication step
)
RATE = 1.0  # r of the ramp u = r*t


def parameters(fmu, vr) -> tuple[float, float]:
    """Return (tau, k)."""
    tau, k = fmu.getReal([vr("tau"), vr("k")])
    return tau, k


def ramp_response(t: float, tau: float, k: float) -> float:
    return k * RATE * (t - tau + tau * math.exp(-t / tau))


def euler_step(
    x: float, t_k: float, u_k: float, du_k: float, tau: float, k: float
) -> float:
    """x at t_k + STEP after the Euler sub-steps of the FMU, with u = u_k + du_k*(t - t_k).

    simulateTo() divides a step into n = ceil(STEP/maxStepSize) equal
    sub-steps h, starting at t_k + j*h.
    """
    n = max(1, math.ceil(STEP / MAX_STEP_SIZE - 1e-9))
    h = STEP / n
    for j in range(n):
        t = t_k + j * h
        u = u_k + du_k * (t - t_k)
        x = x + h * ((-x + k * u) / tau)
    return x


def ramp_step(fmu, vr, n: int, interpolate: bool) -> None:
    """Communication step n of the master: u = r*t_k, with its derivative if interpolate."""
    t_k = n * STEP
    fmu.setReal([vr("u")], [RATE * t_k])
    if interpolate:
        fmu.setRealInputDerivatives([vr("u")], [1], [RATE])
    fmu.doStep(currentCommunicationPoint=t_k, communicationStepSize=STEP)


def test_ramp_with_derivatives_repeats_the_euler_recursion(initialized_fmu, vr) -> None:
    fmu = initialized_fmu
    tau, k = parameters(fmu, vr)

    x = 0.0
    for n in range(100):
        ramp_step(fmu, vr, n, interpolate=True)
        x = euler_step(x, n * STEP, RATE * n * STEP, RATE, tau, k)
        assert fmu.getReal([vr("y")])[0] == pytest.approx(x, rel=1e-12, abs=1e-15)


def test_ramp_with_derivatives_follows_the_analytic_solution(new_fmu, vr) -> None:
    """With the derivatives within Euler's error of the ramp response, while
    holding the input lags by about k*r*h/2.

    Measured over 0 < t <= 1: interpolated at most 1.8e-4 (the transient
    at the start), 4.2e-6 at t = 1; held 4.55e-3 from t = 0.75 on, where
    k*r*h/2 = 5e-3."""
    interpolated = initialize(new_fmu("interpolated"))
    held = initialize(new_fmu("held"))
    tau, k = parameters(interpolated, vr)

    for n in range(100):
        ramp_step(interpolated, vr, n, interpolate=True)
        ramp_step(held, vr, n, interpolate=False)
        t = (n + 1) * STEP
        exact = ramp_response(t, tau, k)
        assert abs(interpolated.getReal([vr("y")])[0] - exact) < 2.5e-4, f"t = {t}"
        if t >= 0.75:
            lag = exact - held.getReal([vr("y")])[0]
            assert 4e-3 < lag < k * RATE * STEP / 2, f"t = {t}"

    assert abs(interpolated.getReal([vr("y")])[0] - exact) < 1e-5


@pytest.mark.parametrize("when", ["instantiated", "initialization mode"])
def test_derivative_set_before_the_first_step_acts_in_it(new_fmu, vr, when) -> None:
    """FMI 2.0.5, section 4.2.4: in instantiated "one can set input
    derivatives", and in Initialization Mode, as inputs can be set there."""
    fmu = new_fmu()
    if when == "instantiated":
        fmu.setRealInputDerivatives([vr("u")], [1], [RATE])
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    if when == "initialization mode":
        fmu.setRealInputDerivatives([vr("u")], [1], [RATE])
    fmu.exitInitializationMode()
    tau, k = parameters(fmu, vr)

    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STEP)

    expected = euler_step(0.0, 0.0, 0.0, RATE, tau, k)
    assert expected > 0.0  # held at u = 0, y would stay 0
    assert fmu.getReal([vr("y")])[0] == pytest.approx(expected, rel=1e-12)


def test_step_without_new_derivatives_holds_the_input(initialized_fmu, vr) -> None:
    """The derivatives hold for one step: the next one holds u again,
    unless the master sets them again."""
    fmu = initialized_fmu
    tau, k = parameters(fmu, vr)
    ramp_step(fmu, vr, 0, interpolate=True)
    x = euler_step(0.0, 0.0, 0.0, RATE, tau, k)

    fmu.setReal([vr("u")], [RATE * STEP])
    fmu.doStep(currentCommunicationPoint=STEP, communicationStepSize=STEP)

    x = euler_step(x, STEP, RATE * STEP, 0.0, tau, k)
    assert fmu.getReal([vr("y")])[0] == pytest.approx(x, rel=1e-12)


def test_input_reads_the_value_set(initialized_fmu, vr) -> None:
    """After a step with a derivative the input still reads the value the
    master set, not the value it reached at the end of the step."""
    fmu = initialized_fmu
    ramp_step(fmu, vr, 0, interpolate=False)
    ramp_step(fmu, vr, 1, interpolate=True)

    assert fmu.getReal([vr("u")])[0] == RATE * STEP
