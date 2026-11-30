"""Tests of the robertson model: severe stiffness and a linear invariant.

    dy1/dt = -0.04*y1 + 1e4*y2*y3
    dy2/dt =  0.04*y1 - 1e4*y2*y3 - 3e7*y2^2
    dy3/dt =  3e7*y2^2,   y(0) = (1, 0, 0)

The derivatives sum to 0, so y1 + y2 + y3 = 1; the model is integrated with
ROS34PW2 and its analytic Jacobian, whose column sums are 0 too, so the sum
holds to rounding. Reference at t = 40 (SciPy's Radau at rtol = 1e-10; the
values quoted by Hairer & Wanner): y1 = 0.7158271, y2 = 9.185535e-6,
y3 = 0.2841637.
"""

import math

REFERENCE = (0.7158271, 9.185535e-6, 0.2841637)
STEP_SIZE = 0.1
STOP_TIME = 40.0


def simulate(fmu, vr) -> list[tuple[float, float, float]]:
    """The outputs at the communication points from STEP_SIZE to STOP_TIME."""
    outputs = [vr("y1"), vr("y2"), vr("y3")]
    values = []
    for k in range(round(STOP_TIME / STEP_SIZE)):
        fmu.doStep(
            currentCommunicationPoint=k * STEP_SIZE, communicationStepSize=STEP_SIZE
        )
        values.append(tuple(fmu.getReal(outputs)))
    return values


def test_concentrations_sum_to_one(initialized_fmu, vr) -> None:
    for values in simulate(initialized_fmu, vr):
        assert abs(sum(values) - 1.0) <= 1e-10, f"sum {sum(values)}"


def test_concentrations_stay_non_negative(initialized_fmu, vr) -> None:
    for values in simulate(initialized_fmu, vr):
        assert min(values) >= -1e-12, f"concentrations {values}"


def test_reference_values_at_t_40(initialized_fmu, vr) -> None:
    final = simulate(initialized_fmu, vr)[-1]
    for value, reference in zip(final, REFERENCE):
        assert math.isclose(value, reference, rel_tol=1e-4), (
            f"{value} instead of {reference}"
        )
