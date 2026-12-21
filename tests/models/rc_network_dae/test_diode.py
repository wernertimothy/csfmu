"""Tests of the rc_network_dae model with a diode from the node to ground.

    C*dv_C/dt = (v_n - v_C)/R2
            0 = (u - v_n)/R1 - (v_n - v_C)/R2 - I_s*(exp(v_n/V_T) - 1)

With use_diode the algebraic equation is nonlinear: the diode conducts
little below its forward voltage (about 0.5 V) and exponentially more above,
so it holds the node near that voltage. After a step of the source the full
Newton step overshoots the forward voltage, and the solver damps it: without
damping, the jump from 1 to 5 V would take 32 iterations with the capacitor
discharged and 12 to 17 with it charged to 0.2 ... 0.4 V (as at t = 1 below),
a start at 0 V with 5 V applied 84 (measured in Python). Damped, the jump
takes 5 or 6 (measured in C).

There is no closed-form solution. The oracles: the node voltage solves the
algebraic equation to within the bound of the solver (a bisection in Python,
and the residual), and the capacitor voltage converges with the order of
RUNGE_KUTTA_4 as the step shrinks (self-convergence).
"""

import itertools
import math

import numpy as np
import pytest
from fmpy.fmi1 import FMICallException
from fmpy.fmi2 import fmi2OK

from tests.fmu_helpers import do_step_status, initialize

# Start values of the model
R1 = R2 = 1000.0
I_S, V_T = 1e-12, 0.025
U_START = 1.0

# The source steps from U_START to U_JUMP at T_JUMP (a communication point)
T_JUMP, U_JUMP, STOP, STEP = 1.0, 5.0, 3.0, 0.1

# The model's tolerance (its default experiment): within a step the solver of
# the algebraic equation stops where its estimate of the error left in v_n is
# within 1e-3 * (0.01 * RTOL * nominal + RTOL * |v_n|), nominal 1 V
RTOL = 1e-6

# Self-convergence of v_C(2 s) at u = 1 V: differences of successive halvings
# of the step, measured 1.0e-7, 6.0e-9, 3.8e-10 (slopes 4.07 and 3.98; the
# next halving gives 3.6e-11, slope 3.42: there the error of the algebraic
# solutions, within 1e-3 of the tolerance, begins to show)
CONVERGENCE_STEPS = (0.1, 0.05, 0.025, 0.0125)
CONVERGENCE_TIME = 2.0


def residual(u: float, v_n: float, v_c: float) -> float:
    """The current balance at the node (A): 0 for a solution."""
    return (u - v_n) / R1 - (v_n - v_c) / R2 - I_S * (math.exp(v_n / V_T) - 1.0)


def solver_bound(v_n: float) -> float:
    """The error of v_n (V) within which a step leaves it: the bound of the
    algebraic solver at the model's tolerance."""
    return 1e-3 * (0.01 * RTOL + RTOL * abs(v_n))


def node_voltage(u: float, v_c: float) -> float:
    """The solution of the algebraic equation by bisection (g falls in v_n)."""
    low, high = -1.0, 1.0
    for _ in range(200):
        middle = 0.5 * (low + high)
        if residual(u, middle, v_c) > 0.0:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def convergence_order(step_sizes, errors) -> float:
    """Least-squares slope of log(error) over log(step size)."""
    slope, _ = np.polyfit(np.log(step_sizes), np.log(errors), 1)
    return slope


def diode_fmu(new_fmu, vr, **instance):
    """An instantiated FMU with use_diode (a fixed parameter, set before the initialization)."""
    fmu = new_fmu(**instance)
    fmu.setBoolean([vr("use_diode")], [True])
    return fmu


def test_the_bisection_solves_the_algebraic_equation() -> None:
    """The oracle itself: the residual vanishes at the bisection's node voltage."""
    for u, v_c in [(1.0, 0.0), (5.0, 0.3), (-1.0, 0.2)]:
        assert residual(u, node_voltage(u, v_c), v_c) == pytest.approx(0.0, abs=1e-15)


def test_the_node_voltage_follows_the_input_in_initialization_mode(new_fmu, vr) -> None:
    """In Initialization Mode the node voltage follows every input at once:
    each read solves the equation from the guess v_n = 0, at 5 V and 10 V
    only with damping."""
    fmu = diode_fmu(new_fmu, vr)
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()

    for u in (1.0, 5.0, 10.0, -1.0):
        fmu.setReal([vr("u")], [u])
        v_n = fmu.getReal([vr("node_voltage")])[0]
        assert v_n == pytest.approx(node_voltage(u, 0.0), abs=1e-12), u

    fmu.exitInitializationMode()


def test_the_node_voltage_solves_the_equation_also_after_an_input_jump(
    new_fmu, vr
) -> None:
    """The source jumps from 1 to 5 V at a communication point (get, set,
    step): the step succeeds, and at every communication point the node
    voltage is the solution for the published capacitor voltage and input,
    to within the bound of the solver (measured: at most 3.4e-10 V from the
    bisection, 0.67 of the bound; residual at most 4.5e-12 A)."""
    fmu = initialize(diode_fmu(new_fmu, vr))

    steps = round(STOP / STEP)
    for k in range(steps + 1):
        t = k * STEP
        u, v_c, v_n = fmu.getReal([vr("u"), vr("v_C"), vr("v_n")])
        assert abs(residual(u, v_n, v_c)) <= 1e-10, t
        assert v_n == pytest.approx(node_voltage(u, v_c), abs=solver_bound(v_n)), t
        if k == steps:
            break
        if k == round(T_JUMP / STEP):
            fmu.setReal([vr("u")], [U_JUMP])
        assert do_step_status(fmu, t, STEP) == fmi2OK, t


def test_the_capacitor_voltage_converges_with_the_order_of_the_integrator(
    new_fmu, vr
) -> None:
    """Self-convergence of RUNGE_KUTTA_4 with the nested solution of the
    algebraic equation: halving the step divides the difference of v_C(2 s)
    by about 2^4 (maxStepSize = 0.1, so every step is one integration step)."""
    ends = []
    for step in CONVERGENCE_STEPS:
        fmu = initialize(diode_fmu(new_fmu, vr))
        for k in range(round(CONVERGENCE_TIME / step)):
            fmu.doStep(currentCommunicationPoint=k * step, communicationStepSize=step)
        ends.append(fmu.getReal([vr("v_C")])[0])

    differences = [abs(a - b) for a, b in itertools.pairwise(ends)]
    order = convergence_order(CONVERGENCE_STEPS[:-1], differences)
    assert order == pytest.approx(4.0, abs=0.3), (differences, order)


@pytest.mark.parametrize(
    "name, value, message",
    [
        ("V_T", 0.0, "V_T must be greater than zero, not 0 V."),
        ("I_s", -1e-12, "I_s must not be negative, not -1e-12 A."),
    ],
)
def test_invalid_diode_parameters_fail_the_initialization(
    new_fmu, vr, name, value, message
) -> None:
    """The initialization refuses them by name, before it solves the equation."""
    log = []
    fmu = diode_fmu(new_fmu, vr, log=log)
    fmu.setReal([vr(name)], [value])

    with pytest.raises(FMICallException):
        initialize(fmu)

    assert any(message in text for _, _, text in log), log
