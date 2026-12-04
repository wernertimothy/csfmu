"""Tests of the autocatalytic_reaction model: ROS34PW2 with a Jacobian by finite differences.

    dA/dt = -k*A*B,  dB/dt = k*A*B,  y_A = A,  y_B = B

The total C0 = A + B is constant, and B follows the logistic equation with
the solution

    B(t) = C0 / (1 + (C0/B0 - 1)*exp(-k*C0*t)),   A(t) = C0 - B(t)

A seed B0 = 1e-3 turns A into B in a burst at about 7 ms; afterwards the
model is stiff (eigenvalue -k*C0 = -1000 1/s). The model brings no Jacobian,
so these are the FMU-level tests of the finite-difference Jacobian
(evaluateJacobianWithCurrentDerivatives(), the variant of evaluateJacobian()
that reuses f at the start of the step), which ROS34PW2 evaluates in every
step, and of the finite difference in time for df/dt.

ROS34PW2 is a W-method: it keeps its order with any matrix in place of the
Jacobian, so the accuracy below shows that the finite-difference path works
in the FMU, not how accurate that Jacobian is. Its accuracy is tested against
analytic Jacobians in tests/unit/test_jacobian.c.
"""

import math

from tests.fmu_helpers import initialize


def exact_b(t: float, k: float, a0: float, b0: float) -> float:
    c0 = a0 + b0
    return c0 / (1.0 + (c0 / b0 - 1.0) * math.exp(-k * c0 * t))


def largest_errors(fmu, vr, step: float, stop: float) -> tuple[float, float]:
    """Largest |y_B - B(t)| and |y_A + y_B - C0| at the communication points."""
    k, a0, b0 = fmu.getReal([vr("k"), vr("A"), vr("B")])
    worst = 0.0
    worst_total = 0.0
    for n in range(round(stop / step)):
        fmu.doStep(currentCommunicationPoint=n * step, communicationStepSize=step)
        a, b = fmu.getReal([vr("y_A"), vr("y_B")])
        worst = max(worst, abs(b - exact_b((n + 1) * step, k, a0, b0)))
        worst_total = max(worst_total, abs(a + b - (a0 + b0)))
    return worst, worst_total


def test_follows_the_closed_form_solution(initialized_fmu, vr) -> None:
    """Default experiment: communication steps of 1 ms through the burst to 30 ms.

    Measured: largest error 1.8e-6 at the tolerance 1e-6.
    """
    error, _ = largest_errors(initialized_fmu, vr, 1e-3, 0.03)
    assert error <= 1e-5, f"largest error {error}"


def test_keeps_the_total_concentration(initialized_fmu, vr) -> None:
    """A + B = C0 to rounding: the derivatives and the columns of the
    Jacobian by finite differences sum to exactly 0 (measured: 8.9e-16)."""
    _, total = largest_errors(initialized_fmu, vr, 1e-3, 0.03)
    assert total <= 1e-14, f"largest deviation of A + B from C0: {total}"


def test_error_follows_the_tolerance(new_fmu, vr) -> None:
    """Measured: 1.85e-4, 1.84e-6 and 1.68e-8 at the tolerances 1e-4, 1e-6 and 1e-8."""
    tolerances = (1e-4, 1e-6, 1e-8)
    errors = [
        largest_errors(
            initialize(new_fmu(f"tolerance_{tolerance}"), tolerance=tolerance),
            vr,
            1e-3,
            0.05,
        )[0]
        for tolerance in tolerances
    ]

    for error, tolerance in zip(errors, tolerances):
        assert error <= 10 * tolerance, f"error {error} at tolerance {tolerance}"
    assert errors[0] > 30 * errors[1] > 900 * errors[2], f"errors {errors}"


def test_steps_through_the_stiff_phase_in_long_communication_steps(
    initialized_fmu, vr
) -> None:
    """Communication steps of 0.1 s to 2 s, 30 times the stability limit of an
    explicit method after the burst (measured: largest error 8.2e-13)."""
    error, total = largest_errors(initialized_fmu, vr, 0.1, 2.0)
    assert error <= 1e-9, f"largest error {error}"
    assert total <= 1e-14, f"largest deviation of A + B from C0: {total}"
