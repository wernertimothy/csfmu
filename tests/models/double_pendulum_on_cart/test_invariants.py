"""Physical invariants of the double_pendulum_on_cart model.

The model writes its equations of motion with a mass matrix,
M(q)*q'' = f(q, q', F), and the FMU solves them for q''. These tests check the
solution against energy and momentum, which they compute from the positions
and velocities of the two bobs in the plane, not from the model's M(q):

    bob 1 at (x + l1*sin(theta1), -l1*cos(theta1))
    bob 2 at (x + l1*sin(theta1) + l2*sin(theta2), -l1*cos(theta1) - l2*cos(theta2))

    E = 1/2 M v^2 + 1/2 m1 |v1|^2 + 1/2 m2 |v2|^2 + m1 g y1 + m2 g y2
    p = M v + m1 v1x + m2 v2x

A wrong entry of the mass matrix or the right-hand side shows up as a drift of
E or p that does not vanish with the step size.

Without a force on the cart the system is conservative, so E and p are
constant. With a constant force F, the momentum grows as F*t and the energy by
the work F*(x - x0), so p - F*t and E - F*(x - x0) are constant. RK4 conserves
none of them exactly, but their drift is an integration error and vanishes
with order 4.

With friction in the pivots (b1, b2), the energy falls by the power
b1*omega1^2 + b2*(omega2 - omega1)^2, which the friction dissipates, while the
momentum stays constant: the friction torques act between the bodies. So
E + W stays constant, with W the work of the friction, which the test
integrates by Simpson's rule over pairs of communication steps (an error of
order 4, like RK4's; the trapezoidal rule would only give order 2).

The double pendulum starts with a large swing (theta1 = theta2 = 2.5 rad), in
which its motion is chaotic: the trajectories of the three step sizes part
after a few seconds, but the drift of each stays an integration error. Every
communication step is a single integration step, because it is not larger
than maxStepSize (1e-3).
"""

import math

import numpy as np

from tests.fmu_helpers import initialize

STOP_TIME = 10.0
STEP_SIZES = [1e-3, 5e-4, 2.5e-4]
START_ANGLES = (2.5, 2.5)
PARAMETERS = ["M", "m1", "m2", "l1", "l2", "g", "b1", "b2"]
STATES = ["x", "theta1", "theta2", "v", "omega1", "omega2"]


def invariants(p: dict, state: list[float]) -> tuple[float, float]:
    """Energy and horizontal momentum, from the bobs' positions and velocities."""
    _x, theta1, theta2, v, omega1, omega2 = state
    l1, l2 = p["l1"], p["l2"]
    v1x = v + l1 * math.cos(theta1) * omega1
    v1y = l1 * math.sin(theta1) * omega1
    v2x = v1x + l2 * math.cos(theta2) * omega2
    v2y = v1y + l2 * math.sin(theta2) * omega2
    y1 = -l1 * math.cos(theta1)
    y2 = y1 - l2 * math.cos(theta2)
    energy = (
        0.5 * p["M"] * v**2
        + 0.5 * p["m1"] * (v1x**2 + v1y**2)
        + 0.5 * p["m2"] * (v2x**2 + v2y**2)
        + p["g"] * (p["m1"] * y1 + p["m2"] * y2)
    )
    momentum = p["M"] * v + p["m1"] * v1x + p["m2"] * v2x
    return energy, momentum


def dissipation(p: dict, state: list[float]) -> float:
    """Power the friction in the pivots dissipates."""
    omega1, omega2 = state[4], state[5]
    return p["b1"] * omega1**2 + p["b2"] * (omega2 - omega1) ** 2


def largest_drift(
    new_fmu, vr, step_size: float, force: float, damping: float = 0.0
) -> tuple[float, float, float]:
    """Largest |E + W - F*(x - x0) - E0| and |p - F*t - p0| over STOP_TIME, and the work W.

    W is the work of the friction in the pivots (b1 = b2 = damping), by
    Simpson's rule over pairs of communication steps. The momentum is compared
    at every communication point; the energy at every point without damping,
    and at every second one with damping, where W is known.
    """
    fmu = new_fmu(f"h_{step_size}")
    fmu.setReal(
        [vr("theta1"), vr("theta2"), vr("F"), vr("b1"), vr("b2")],
        [*START_ANGLES, force, damping, damping],
    )
    initialize(fmu)

    p = dict(zip(PARAMETERS, fmu.getReal([vr(name) for name in PARAMETERS])))
    references = [vr(name) for name in STATES]
    start = fmu.getReal(references)
    e0, p0 = invariants(p, start)

    drift_e = drift_p = work = 0.0
    powers = [dissipation(p, start)]  # since the last point where W is known
    for k in range(round(STOP_TIME / step_size)):
        fmu.doStep(
            currentCommunicationPoint=k * step_size, communicationStepSize=step_size
        )
        state = fmu.getReal(references)
        energy, momentum = invariants(p, state)
        time = (k + 1) * step_size
        drift_p = max(drift_p, abs(momentum - force * time - p0))

        powers.append(dissipation(p, state))
        if len(powers) == 3:
            work += step_size / 3 * (powers[0] + 4 * powers[1] + powers[2])
            powers = [powers[2]]
        if damping == 0.0 or len(powers) == 1:
            balance = energy + work - force * (state[0] - start[0]) - e0
            drift_e = max(drift_e, abs(balance))
    return drift_e, drift_p, work


def order(step_sizes, drifts) -> float:
    """Least-squares slope of log(drift) over log(step size)."""
    slope, _ = np.polyfit(np.log(step_sizes), np.log(drifts), 1)
    return slope


def test_energy_and_momentum_drift_with_fourth_order(new_fmu, vr) -> None:
    drifts = [largest_drift(new_fmu, vr, h, force=0.0) for h in STEP_SIZES]
    energy = [d[0] for d in drifts]
    momentum = [d[1] for d in drifts]

    # small: 3.2e-7 J (energy) and 5.3e-8 N*s (momentum) at h = 1e-3
    assert energy[0] < 2e-6, f"energy drift {energy}"
    assert momentum[0] < 3e-7, f"momentum drift {momentum}"

    # an integration error, not a modelling error: it vanishes with order 4
    # (measured 3.89 and 4.00)
    assert abs(order(STEP_SIZES, energy) - 4.0) <= 0.3, f"energy drift {energy}"
    assert abs(order(STEP_SIZES, momentum) - 4.0) <= 0.3, f"momentum drift {momentum}"


def test_work_and_impulse_of_a_constant_force_with_fourth_order(new_fmu, vr) -> None:
    """The force reaches the solution: p - F*t and E - F*(x - x0) stay constant."""
    drifts = [largest_drift(new_fmu, vr, h, force=2.0) for h in STEP_SIZES]
    energy = [d[0] for d in drifts]
    momentum = [d[1] for d in drifts]

    # small: 6.1e-7 J and 8.1e-8 N*s at h = 1e-3, while the force does about
    # 100 J of work and gives an impulse of 20 N*s
    assert energy[0] < 3e-6, f"energy drift {energy}"
    assert momentum[0] < 4e-7, f"momentum drift {momentum}"

    # measured 3.96 and 3.98
    assert abs(order(STEP_SIZES, energy) - 4.0) <= 0.3, f"energy drift {energy}"
    assert abs(order(STEP_SIZES, momentum) - 4.0) <= 0.3, f"momentum drift {momentum}"


def test_dissipated_work_balances_the_energy_with_fourth_order(new_fmu, vr) -> None:
    """With friction in the pivots, E + W and p stay constant."""
    runs = [largest_drift(new_fmu, vr, h, force=0.0, damping=0.02) for h in STEP_SIZES]
    energy = [r[0] for r in runs]
    momentum = [r[1] for r in runs]

    # the friction acts: it dissipates 12.16 J of the 13.25 J above rest in 10 s
    assert runs[0][2] > 10.0, f"work of the friction {runs[0][2]}"

    # small: 8.5e-8 J and 2.3e-8 N*s at h = 1e-3
    assert energy[0] < 5e-7, f"energy balance {energy}"
    assert momentum[0] < 1.5e-7, f"momentum drift {momentum}"

    # measured 3.97 and 4.00
    assert abs(order(STEP_SIZES, energy) - 4.0) <= 0.3, f"energy balance {energy}"
    assert abs(order(STEP_SIZES, momentum) - 4.0) <= 0.3, f"momentum drift {momentum}"
