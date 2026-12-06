"""Tests of the digital controller of the digital_balancer model.

An inverted pendulum on a cart, balanced by a digital controller that runs
at the sample hits (every 0.02 s): at every divider-th hit it samples the
states and sets the force of the motor, held until it runs again,

    F_c = clamp(K_x*x + K_v*v + K_psi*psi + K_w*omega, -F_max, F_max),

and a safety switch turns the motor off for good once the pendulum leans
more than psi_max when the controller runs.

The oracle integrates the same closed loop in Python: the equations of
src/models/digital_balancer/equations.c with RK4 on the sub-steps of the FMU
(maxStepSize 1e-3, ten per communication step of 0.01), the force held
between the runs of the controller. A sample hit at a communication point is
processed at the start of the step that begins there, so the outputs at a
communication point t reflect the hits in [0, t).
"""

import math

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import initialize

SAMPLE_TIME = 0.02  # the sample time of the model definition
STEP_SIZE = 0.01  # communication step: a hit at every other communication point
SUBSTEPS = 10  # sub-steps of maxStepSize = 1e-3 per communication step
PUSH_START, PUSH_END, PUSH_FORCE = (
    50,
    60,
    12.0,
)  # the push from 0.5 to 0.6 s (step indices)
END = 600  # 6 s

# Measured: the FMU and the oracle agree to 8.9e-15 (50 and 10 Hz) and 3.7e-13
# (5 Hz, through the fall) on arm64; the margin covers other platforms (D12)
TOLERANCE = 1e-9

STATES = ("state_x", "state_v", "state_psi", "state_omega")


def parameters(fmu, vr) -> dict:
    """The parameters of the FMU, by name."""
    names = ("M", "m", "l", "g", "b", "K_x", "K_v", "K_psi", "K_w", "F_max", "psi_max")
    return dict(zip(names, fmu.getReal([vr(name) for name in names])))


def oracle(p: dict, divider: int, push: bool) -> list[tuple]:
    """(states, F, n, armed) after each communication step, from the closed loop in Python."""

    def f(z, force):
        _, v, psi, omega = z  # the cart position does not enter
        s, c = math.sin(psi), math.cos(psi)
        a = (
            force
            + p["m"] * p["l"] * omega * omega * s
            - p["m"] * p["g"] * s * c
            + (p["b"] / p["l"]) * c * omega
        ) / (p["M"] + p["m"] * s * s)
        return (
            v,
            a,
            omega,
            (p["g"] * s - c * a - p["b"] * omega / (p["m"] * p["l"])) / p["l"],
        )

    def shifted(z, k, h):
        return tuple(zi + h * ki for zi, ki in zip(z, k))

    gains = (p["K_x"], p["K_v"], p["K_psi"], p["K_w"])
    z, force, n, armed = (0.0, 0.0, 0.0, 0.0), 0.0, 0, True
    h = STEP_SIZE / SUBSTEPS
    records = []
    for k in range(END):
        if k % 2 == 0:  # the hit at k*STEP_SIZE, processed at the start of the step
            if n % divider == 0:
                if armed and abs(z[2]) > p["psi_max"]:
                    armed = False
                command = sum(g * s for g, s in zip(gains, z))
                force = max(-p["F_max"], min(p["F_max"], command)) if armed else 0.0
            n += 1
        total = force + (PUSH_FORCE if push and PUSH_START <= k < PUSH_END else 0.0)
        for _ in range(SUBSTEPS):
            k1 = f(z, total)
            k2 = f(shifted(z, k1, h / 2), total)
            k3 = f(shifted(z, k2, h / 2), total)
            k4 = f(shifted(z, k3, h), total)
            z = tuple(
                zi + h / 6 * (a + 2 * b + 2 * c + d)
                for zi, a, b, c, d in zip(z, k1, k2, k3, k4)
            )
        records.append((z, force, n, armed))
    return records


def simulate(new_fmu, vr, divider: int, push: bool) -> tuple[list[tuple], dict]:
    """(states, F, n, armed) after each communication step of the FMU, and its parameters."""
    fmu = new_fmu()
    fmu.setInteger([vr("divider")], [divider])
    initialize(fmu)
    records = []
    for k in range(END):
        if push:
            fmu.setReal(
                [vr("F_push")], [PUSH_FORCE if PUSH_START <= k < PUSH_END else 0.0]
            )
        fmu.doStep(
            currentCommunicationPoint=k * STEP_SIZE, communicationStepSize=STEP_SIZE
        )
        states = tuple(fmu.getReal([vr(name) for name in STATES]))
        records.append(
            (
                states,
                fmu.getReal([vr("F")])[0],
                fmu.getInteger([vr("n")])[0],
                fmu.getBoolean([vr("armed")])[0],
            )
        )
    return records, parameters(fmu, vr)


def test_upright_pendulum_stays_at_rest(new_fmu, vr) -> None:
    """Upright and at rest is an equilibrium: without a push nothing moves, and the motor stays at 0."""
    records, _ = simulate(new_fmu, vr, divider=1, push=False)
    for states, force, _, armed in records:
        assert states == (0.0, 0.0, 0.0, 0.0)
        assert force == 0.0
        assert armed


@pytest.mark.parametrize("divider", [1, 5, 10], ids=["50Hz", "10Hz", "5Hz"])
def test_closed_loop_matches_the_oracle(new_fmu, vr, divider) -> None:
    """After the push, states, force, hit count and safety switch follow the closed loop, at every rate."""
    records, p = simulate(new_fmu, vr, divider, push=True)
    expected = oracle(p, divider, push=True)
    for k, (actual, exact) in enumerate(zip(records, expected)):
        t = (k + 1) * STEP_SIZE
        assert actual[0] == pytest.approx(exact[0], abs=TOLERANCE), (
            f"states at t = {t:.2f}"
        )
        assert actual[1] == pytest.approx(exact[1], abs=TOLERANCE), (
            f"force at t = {t:.2f}"
        )
        assert actual[2] == exact[2], f"hit count at t = {t:.2f}"
        assert bool(actual[3]) == exact[3], f"safety switch at t = {t:.2f}"


def test_force_changes_only_when_the_controller_runs(new_fmu, vr) -> None:
    """With divider 5 the controller runs every 0.1 s, so the force is a staircase of steps of 0.1 s.

    The run at t_u = j*0.1 is processed at the start of the step from t_u, so
    the force read at t_u is still the old one, and the new one shows at t_u + 0.01.
    """
    records, _ = simulate(new_fmu, vr, divider=5, push=True)
    forces = [0.0] + [force for _, force, _, _ in records]  # the force at k*STEP_SIZE
    changes = [k for k in range(1, len(forces)) if forces[k] != forces[k - 1]]
    assert changes, "the controller never changed the force"
    for k in changes:
        assert (k - 1) % 10 == 0, (
            f"the force changed in the step from t = {(k - 1) * STEP_SIZE:.2f}"
        )


def test_slow_controller_loses_the_pendulum_and_turns_the_motor_off(
    new_fmu, vr
) -> None:
    """At 5 Hz the push throws the pendulum beyond 30 deg: the safety switch turns the motor off for good.

    The pendulum then falls and comes to rest hanging down (psi = +-180 deg),
    slowed by the friction in its pivot.
    """
    records, p = simulate(new_fmu, vr, divider=10, push=True)
    disarmed = [k for k, (_, _, _, armed) in enumerate(records) if not armed]
    assert disarmed, "the safety switch never turned the motor off"

    first = disarmed[0]
    assert disarmed == list(range(first, END)), (
        "the safety switch turned the motor on again"
    )
    assert all(force == 0.0 for _, force, _, _ in records[first:])
    # the switch acts at the run of the controller at 1.8 s (in the step from 1.8 s)
    assert (first + 1) * STEP_SIZE == pytest.approx(1.81)
    assert abs(records[first][0][2]) > p["psi_max"]
    assert abs(math.degrees(records[-1][0][2])) == pytest.approx(180.0, abs=5.0)


def test_hit_count_counts_the_hits_before_each_communication_point(new_fmu, vr) -> None:
    """n is the number of sample hits in [0, t): the hit at t itself belongs to the next step."""
    records, _ = simulate(new_fmu, vr, divider=1, push=False)
    for k, (_, _, n, _) in enumerate(records):
        steps = k + 1  # t = steps*STEP_SIZE; hits at every other communication point
        assert n == (steps + 1) // 2, f"t = {steps * STEP_SIZE:.2f}"


def test_divider_below_one_is_refused(new_fmu, vr) -> None:
    """The initialization refuses a divider of 0, with the model's reason in the log."""
    log: list = []
    fmu = new_fmu(log=log)
    fmu.setInteger([vr("divider")], [0])
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    with pytest.raises(FMICallException):
        fmu.exitInitializationMode()
    assert any("divider must be at least 1, not 0" in str(entry) for entry in log)
