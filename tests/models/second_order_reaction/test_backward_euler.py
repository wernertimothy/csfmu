"""Tests of the second_order_reaction model: backward Euler with Newton's method.

    dA/dt = -k*A^2,  y = A,  A(t) = A0 / (1 + k*A0*t)

The model is stiff at the start (k*A0 = 1e4 1/s) and integrated with
BACKWARD_EULER at maxStepSize = 0.01, where h*k*A0 = 100. Every step solves
A(t + h) = A(t) - h*k*A(t + h)^2 by Newton's method; its root is

    A(t + h) = 2*A(t) / (1 + sqrt(1 + 4*h*k*A(t)))

so the FMU must follow this recursion to the accuracy of Newton's method,
and approach the analytic solution with order 1.
"""

import math

from tests.fmu_helpers import advance, initialize

MAX_STEP_SIZE = 0.01


def rate_constant(fmu, vr) -> float:
    return fmu.getReal([vr("k")])[0]


def backward_euler(a: float, h: float, k: float) -> float:
    """One step of backward Euler: the positive root of a1 = a - h*k*a1^2."""
    return 2.0 * a / (1.0 + math.sqrt(1.0 + 4.0 * h * k * a))


def test_follows_the_backward_euler_recursion(initialized_fmu, vr) -> None:
    """At every communication point, communication steps of 3 sub-steps."""
    fmu = initialized_fmu
    k = rate_constant(fmu, vr)
    step = 3 * MAX_STEP_SIZE
    expected = fmu.getReal([vr("y")])[0]

    worst = 0.0
    for n in range(30):
        fmu.doStep(currentCommunicationPoint=n * step, communicationStepSize=step)
        for _ in range(3):
            expected = backward_euler(expected, MAX_STEP_SIZE, k)
        worst = max(worst, abs(fmu.getReal([vr("y")])[0] - expected) / expected)

    assert worst <= 1e-12, f"largest relative deviation {worst}"


def test_converges_with_order_one(new_fmu, vr) -> None:
    """Error at t = 1 against A0/(1 + k*A0*t) for steps h <= maxStepSize.

    Measured slopes 0.934 to 0.939: the stiff start (h*k*A0 = 100 at the
    largest step) keeps the error slightly above the asymptotic order 1.
    """
    steps = [0.01, 0.005, 0.0025, 0.00125]
    errors = []
    for h in steps:
        fmu = initialize(new_fmu(f"h_{h}"))
        k = rate_constant(fmu, vr)
        end = advance(fmu, 1.0, h)
        errors.append(abs(fmu.getReal([vr("y")])[0] - 1.0 / (1.0 + k * end)))

    for coarse, fine, h_coarse, h_fine in zip(errors, errors[1:], steps, steps[1:]):
        slope = math.log(coarse / fine) / math.log(h_coarse / h_fine)
        assert abs(slope - 1.0) <= 0.1, (
            f"slope {slope} between h = {h_coarse} and {h_fine}"
        )


def test_stays_positive_and_decays(initialized_fmu, vr) -> None:
    """Backward Euler keeps the concentration positive for any step: no oscillation, no overshoot."""
    fmu = initialized_fmu
    previous = fmu.getReal([vr("y")])[0]
    for n in range(100):
        fmu.doStep(currentCommunicationPoint=n * 0.01, communicationStepSize=0.01)
        current = fmu.getReal([vr("y")])[0]
        assert 0.0 < current < previous
        previous = current
