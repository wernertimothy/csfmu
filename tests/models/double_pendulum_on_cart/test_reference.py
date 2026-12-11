"""The double_pendulum_on_cart model against a Python RK4 of its equations.

The model writes M(q)*q'' = f(q, q', F) and leaves the solution for q'' to the
FMU. The reference here takes the same equations, solves them with
numpy.linalg.solve and integrates them with the classic RK4 at the FMU's
steps. Both integrate the same system with the same method, so they agree to
rounding: a difference above that would come from how the FMU solves the
mass matrix or feeds the solution to the integrator.

The double pendulum is chaotic at large swings, where rounding grows by about
ten orders of magnitude in 10 s. The test runs from the model's start values
(theta1 = 1.0, theta2 = 1.5 rad), a large but regular swing, over which a
difference of rounding stays at that level: once without and once with
friction in the pivots (b1, b2), whose torques belong to the right-hand side.
"""

import math

import numpy as np
import pytest

from tests.fmu_helpers import initialize

STOP_TIME = 10.0
COMMUNICATION_STEP = 0.01
SUBSTEPS = 10  # the FMU's sub-steps: 0.01 split by maxStepSize = 1e-3
PARAMETERS = ["M", "m1", "m2", "l1", "l2", "g", "b1", "b2"]
STATES = ["x", "theta1", "theta2", "v", "omega1", "omega2"]


def derivatives(p: dict, state: np.ndarray, force: float) -> np.ndarray:
    """dx/dt of the double pendulum on a cart, solved from M(q)*q'' = f."""
    _x, theta1, theta2, _v, omega1, omega2 = state
    M, m1, m2, l1, l2, g, b1, b2 = (p[name] for name in PARAMETERS)
    c1, s1 = math.cos(theta1), math.sin(theta1)
    c2, s2 = math.cos(theta2), math.sin(theta2)
    c12, s12 = math.cos(theta1 - theta2), math.sin(theta1 - theta2)
    mass_matrix = np.array(
        [
            [M + m1 + m2, (m1 + m2) * l1 * c1, m2 * l2 * c2],
            [(m1 + m2) * l1 * c1, (m1 + m2) * l1**2, m2 * l1 * l2 * c12],
            [m2 * l2 * c2, m2 * l1 * l2 * c12, m2 * l2**2],
        ]
    )
    right_hand_side = np.array(
        [
            force + (m1 + m2) * l1 * s1 * omega1**2 + m2 * l2 * s2 * omega2**2,
            -m2 * l1 * l2 * s12 * omega2**2
            - (m1 + m2) * g * l1 * s1
            - b1 * omega1
            + b2 * (omega2 - omega1),
            m2 * l1 * l2 * s12 * omega1**2 - m2 * g * l2 * s2 - b2 * (omega2 - omega1),
        ]
    )
    return np.concatenate([state[3:], np.linalg.solve(mass_matrix, right_hand_side)])


def rk4_step(p: dict, state: np.ndarray, h: float, force: float) -> np.ndarray:
    k1 = derivatives(p, state, force)
    k2 = derivatives(p, state + h / 2 * k1, force)
    k3 = derivatives(p, state + h / 2 * k2, force)
    k4 = derivatives(p, state + h * k3, force)
    return state + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)


@pytest.mark.parametrize("damping", [0.0, 0.02])
def test_matches_a_python_rk4_of_the_mass_matrix_form(new_fmu, vr, damping) -> None:
    fmu = new_fmu(f"damping_{damping}")
    fmu.setReal([vr("b1"), vr("b2")], [damping, damping])
    initialize(fmu)
    p = dict(zip(PARAMETERS, fmu.getReal([vr(name) for name in PARAMETERS])))
    references = [vr(name) for name in STATES]
    state = np.array(fmu.getReal(references))
    assert list(state[:3]) == [0.0, 1.0, 1.5], (
        "the test expects the model's start values"
    )

    largest = 0.0
    for k in range(round(STOP_TIME / COMMUNICATION_STEP)):
        t = k * COMMUNICATION_STEP
        fmu.doStep(
            currentCommunicationPoint=t, communicationStepSize=COMMUNICATION_STEP
        )

        # the sub-step of the FMU, computed with the same operations
        h = ((t + COMMUNICATION_STEP) - t) / SUBSTEPS
        for _ in range(SUBSTEPS):
            state = rk4_step(p, state, h, force=0.0)
        largest = max(
            largest, np.max(np.abs(np.array(fmu.getReal(references)) - state))
        )

    # measured 2.0e-13 (undamped) and 1.0e-13 (damped): rounding, LU of the FMU
    # vs. numpy.linalg.solve
    assert largest < 1e-10, f"largest difference {largest}"


def test_initialization_sets_the_outputs_from_the_states(initialized_fmu, vr) -> None:
    fmu = initialized_fmu
    outputs = fmu.getReal([vr("cart_position"), vr("angle1"), vr("angle2")])
    states = fmu.getReal([vr("x"), vr("theta1"), vr("theta2")])
    assert outputs == states


def test_initialize_reads_parameters(new_fmu, vr) -> None:
    """A heavier lower bob gives another trajectory: the parameters reach M(q) and f."""
    angles = []
    for m2 in (0.5, 2.0):
        fmu = new_fmu(f"m2_{m2}")
        fmu.setReal([vr("m2")], [m2])
        initialize(fmu)
        fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.5)
        angles.append(fmu.getReal([vr("angle1")])[0])
    assert abs(angles[0] - angles[1]) > 1e-3, f"angle1 at 0.5 s: {angles}"
