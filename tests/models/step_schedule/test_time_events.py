"""Tests of the time events with the step_schedule model.

    tau*dx/dt = -x + u_s,   u_s = u_hi for t_on <= t < t_off, else u_lo

u_s is piecewise constant, so the solution is a chain of exponentials,
continuous at t_on and t_off. The FMU ends its integration steps exactly at
the switching times (time events), so its error is the one of RK4 on
smooth pieces. An integration that stepped through a switch would make an
error of order h there instead.

A switch at a communication point is processed at the start of the step
that begins there: u_s read at t_on still shows u_lo (the left limit), as
at a sample hit. A switch counts as being at a communication point within
1e-9*max(1, |t|), so a master whose clock adds up its step sizes sees the
same switches.
"""

import math

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import advance, initialize

# Start values of the model
TAU, T_ON, T_OFF, U_LO, U_HI = 0.5, 0.33, 1.71, 0.0, 1.0

STOP = 3.0


def tolerance(t: float) -> float:
    """Distance within which a switch counts as being at t, as in the FMU (src/simulation.c)."""
    return 1e-9 * max(1.0, abs(t))


def exact_y(t: float, t0: float = 0.0, x0: float = 0.0) -> float:
    """y(t) of the piecewise solution from x(t0) = x0."""
    x, a = x0, t0
    for b in sorted(e for e in (T_ON, T_OFF) if t0 < e < t) + [t]:
        u = U_HI if T_ON <= a < T_OFF else U_LO
        x = u + (x - u) * math.exp(-(b - a) / TAU)
        a = b
    return x


def expected_u_s(t: float) -> float:
    """u_s at the communication point t: the switches before t (up to the tolerance) have been processed."""
    switches = sum(e < t - tolerance(t) for e in (T_ON, T_OFF))
    return U_HI if switches == 1 else U_LO


def read_results(fmu, vr) -> tuple[float, float, int]:
    y, u_s = fmu.getReal([vr("y"), vr("u_s")])
    return y, u_s, fmu.getInteger([vr("phase")])[0]


# Largest error of y at the communication points, about 5 times the measured
# error of the FMU (RUNGE_KUTTA_4, maxStepSize 0.25). Measured on Timo's Mac:
# 2.2e-4, 5.2e-6, 4.2e-8 and 5.0e-10; the same RK4 in Python stepping through
# the switches instead (u_s from the time at every stage) makes errors of
# 5.6e-2, 2.3e-2, 1.1e-2 and 3.3e-3, of order h.
BOUNDS = {0.25: 1e-3, 0.1: 2e-5, 0.03: 2e-7, 0.01: 2e-9}


@pytest.mark.parametrize(
    "step_size",
    list(BOUNDS),
    ids=["h=0.25", "h=0.1", "h=0.03 (on t_on)", "h=0.01 (on t_on)"],
)
def test_trajectory_matches_the_piecewise_solution(
    initialized_fmu, vr, step_size
) -> None:
    """y follows the exponentials at the accuracy of RK4, far below the O(h) error of stepping through a switch.

    With h = 0.25 and h = 0.1 the switches lie inside communication steps;
    with h = 0.03 and h = 0.01 they lie on communication points.
    """
    fmu = initialized_fmu
    for j in range(round(STOP / step_size)):
        fmu.doStep(
            currentCommunicationPoint=j * step_size, communicationStepSize=step_size
        )
        t = (j + 1) * step_size
        y, u_s, _ = read_results(fmu, vr)
        assert y == pytest.approx(exact_y(t), abs=BOUNDS[step_size]), f"t = {t}"
        assert u_s == expected_u_s(t), f"t = {t}"


def test_switch_at_a_communication_point_is_processed_by_the_next_step(
    initialized_fmu, vr
) -> None:
    """With h = 0.01, u_s at t_on and t_off shows the value before the switch; the next step switches."""
    fmu = initialized_fmu

    end = advance(fmu, T_ON)
    assert end == pytest.approx(T_ON, abs=1e-15)
    assert read_results(fmu, vr)[1:] == (U_LO, 0)

    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=0.01)
    assert read_results(fmu, vr)[1:] == (U_HI, 1)

    end = advance(fmu, T_OFF - T_ON - 0.01, start=end + 0.01)
    assert end == pytest.approx(T_OFF, abs=1e-14)
    assert read_results(fmu, vr)[1:] == (U_HI, 1)

    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=0.01)
    assert read_results(fmu, vr)[1:] == (U_LO, 2)


def test_master_that_sums_up_its_steps_sees_the_same_switches(
    initialized_fmu, vr
) -> None:
    """Communication points from a running sum (t += h) differ from t_on and t_off by rounding; u_s switches at the same points.

    After 171 steps of 0.01, the sum is 1.7100000000000013 instead of 1.71.
    """
    fmu = initialized_fmu
    step_size = 0.01
    t = 0.0
    for j in range(round(STOP / step_size)):
        fmu.doStep(currentCommunicationPoint=t, communicationStepSize=step_size)
        t += step_size
        nominal = (j + 1) * step_size
        y, u_s, _ = read_results(fmu, vr)
        assert u_s == expected_u_s(nominal), f"t = {t!r}"
        assert y == pytest.approx(exact_y(nominal), abs=BOUNDS[step_size]), f"t = {t!r}"


@pytest.mark.parametrize(
    "start, phase, u_s", [(1.0, 1, U_HI), (2.0, 2, U_LO)], ids=["t0=1", "t0=2"]
)
def test_later_start_begins_in_the_phase_of_the_start_time(
    new_fmu, vr, start, phase, u_s
) -> None:
    """The initialization sets the phase from the start time: right in Initialization Mode and after it."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=start)
    fmu.enterInitializationMode()
    assert read_results(fmu, vr)[1:] == (u_s, phase)
    fmu.exitInitializationMode()

    step_size = 0.1
    for j in range(round((STOP - start) / step_size)):
        fmu.doStep(
            currentCommunicationPoint=start + j * step_size,
            communicationStepSize=step_size,
        )
        t = start + (j + 1) * step_size
        y, read_u_s, _ = read_results(fmu, vr)
        assert y == pytest.approx(exact_y(t, t0=start), abs=BOUNDS[0.1]), f"t = {t}"
        assert read_u_s == expected_u_s(t), f"t = {t}"


def test_start_at_the_switching_time_switches_in_the_first_step(new_fmu, vr) -> None:
    """A start at t_on shows u_lo at t_on, like any communication point at t_on; the first step switches."""
    fmu = initialize(new_fmu(), startTime=T_ON)
    assert read_results(fmu, vr) == (0.0, U_LO, 0)

    fmu.doStep(currentCommunicationPoint=T_ON, communicationStepSize=0.1)

    y, u_s, phase = read_results(fmu, vr)
    assert (u_s, phase) == (U_HI, 1)
    assert y == pytest.approx(exact_y(T_ON + 0.1, t0=T_ON), abs=BOUNDS[0.1])


def test_restored_state_before_a_switch_repeats_the_step(new_fmu, vr) -> None:
    """An FMU state saved before t_on repeats the step across t_on bit for bit."""
    fmu = initialize(new_fmu())
    end = advance(fmu, 0.3, step_size=0.1)
    state = fmu.getFMUstate()

    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=0.1)
    first = read_results(fmu, vr)

    fmu.setFMUstate(state)
    assert read_results(fmu, vr)[2] == 0
    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=0.1)
    assert read_results(fmu, vr) == first
    assert first[2] == 1
    fmu.freeFMUstate(state)


def test_switching_times_out_of_order_fail_the_initialization(new_fmu, vr) -> None:
    """t_off before t_on has no pulse: the initialization refuses it."""
    log = []
    fmu = new_fmu(log=log)
    fmu.setReal([vr("t_off")], [0.2])

    with pytest.raises(FMICallException):
        initialize(fmu)

    assert any(
        "t_on must be before t_off (t_on = 0.33 s, t_off = 0.2 s)." in text
        for _, _, text in log
    ), log
