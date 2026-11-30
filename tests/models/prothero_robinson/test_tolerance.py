"""Tests of the prothero_robinson model: a stiff, time-dependent problem on ROS34PW2.

    dx/dt = -k*(d + c*d^3) + dg/dt,  d = x - g(t),  g(t) = sin(omega*t),  y = x

The deviation d obeys dd/dt = -k*(d + c*d^3), which has the solution

    d(t) = d0*exp(-k*t) / sqrt(1 + c*d0^2*(1 - exp(-2*k*t)))

so x(t) = g(t) + d(t) is known exactly. The model is stiff (k = 1e4) and
nonlinear in x (c = 1), and provides df/dx and df/dt, which ROS34PW2 uses in
every step. In communication steps of maxStepSize = 0.1 the step size is
chosen by the error estimate, and the error follows the tolerance (measured
in a Python model of the method: 2.8e-6, 7.8e-8 and 5.6e-9 at 1e-4, 1e-6 and
1e-8).
"""

import math

from tests.fmu_helpers import initialize

STEP_SIZE = 0.1
STOP_TIME = 2.0


def exact(t: float, k: float, c: float, omega: float, d0: float) -> float:
    decay = math.exp(-k * t)
    return math.sin(omega * t) + d0 * decay / math.sqrt(
        1.0 + c * d0 * d0 * (1.0 - decay * decay)
    )


def largest_error(new_fmu, vr, tolerance: float) -> float:
    """Largest |y - x_exact| at the communication points from 0 to STOP_TIME."""
    fmu = initialize(new_fmu(f"tolerance_{tolerance}"), tolerance=tolerance)
    k, c, omega, x0 = fmu.getReal([vr(name) for name in ["k", "c", "omega", "x"]])
    d0 = x0 - math.sin(0.0)

    worst = 0.0
    for n in range(round(STOP_TIME / STEP_SIZE)):
        fmu.doStep(
            currentCommunicationPoint=n * STEP_SIZE, communicationStepSize=STEP_SIZE
        )
        t = (n + 1) * STEP_SIZE
        worst = max(worst, abs(fmu.getReal([vr("y")])[0] - exact(t, k, c, omega, d0)))
    return worst


def test_error_follows_the_tolerance(new_fmu, vr) -> None:
    errors = [largest_error(new_fmu, vr, tolerance) for tolerance in (1e-4, 1e-6, 1e-8)]

    for error, tolerance in zip(errors, (1e-4, 1e-6, 1e-8)):
        assert error <= tolerance, f"error {error} at tolerance {tolerance}"
    assert errors[0] > errors[1] > errors[2], f"errors {errors}"


def test_follows_the_smooth_solution(initialized_fmu, vr) -> None:
    """After the fast transient (about 1/k), y follows g = sin(omega*t)."""
    fmu = initialized_fmu
    for n in range(100):
        fmu.doStep(currentCommunicationPoint=n * 0.01, communicationStepSize=0.01)
        y, g = fmu.getReal([vr("y"), vr("g")])
        assert abs(y - g) < 1e-6, f"y - g = {y - g} at t = {(n + 1) * 0.01}"
