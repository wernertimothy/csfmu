"""Tests of the rc_network_dae model: an index-1 DAE (algebraic equations).

    C*dv_C/dt = (v_n - v_C)/R2
            0 = (u - v_n)/R1 - (v_n - v_C)/R2 - v_n/R3

This is the linear network (use_diode = false, the default); test_diode.py
tests the network with a diode instead of R3.

The node voltage v_n is an algebraic variable: the FMU solves the current
balance at the node for it before every evaluation of the equations. The
analytic solution: seen from the capacitor, the source and R1, R3 form a
Thevenin source V_th = u*R3/(R1 + R3) behind R_th = R2 + R1*R3/(R1 + R3), so

    v_C(t) = V_th + (v_C(t0) - V_th)*exp(-(t - t0)/tau),   tau = R_th*C
    v_n    = (u/R1 + v_C/R2) / (1/R1 + 1/R2 + 1/R3)

for an input u held from t0. The node voltage follows the input at once,
through the algebraic equation, so the output node_voltage declares
dependsOn = "u".
"""

import math

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import initialize

# Start values of the model
R1 = R2 = R3 = 1000.0
C = 1e-3
U_START = 1.0

CONDUCTANCE = 1 / R1 + 1 / R2 + 1 / R3
TAU = (R2 + R1 * R3 / (R1 + R3)) * C  # 1.5 s

# The input steps from U_START to U_SWITCHED at T_SWITCH, a communication
# point of every step size below
T_SWITCH, U_SWITCHED, STOP = 3.0, 3.0, 6.0

# Largest errors over 0 ... 6 s (RUNGE_KUTTA_4, maxStepSize = 0.1). Measured
# on Timo's Mac, for v_C and v_n: 7.8e-8 and 2.6e-8 with communication steps
# of 0.1, 3.7e-8 and 1.2e-8 with 0.25 (three sub-steps of 0.083), 6.0e-10 and
# 2.0e-10 with 0.03: order 4. The asserted bounds are about 5 times these
TOLERANCES = {0.1: (4e-7, 1.3e-7), 0.25: (2e-7, 6e-8), 0.03: (3e-9, 1e-9)}


def thevenin_voltage(u: float) -> float:
    return u * R3 / (R1 + R3)


def node_voltage(u: float, v_c: float) -> float:
    """The solution of the algebraic equation for v_n."""
    return (u / R1 + v_c / R2) / CONDUCTANCE


def residual(u: float, v_n: float, v_c: float) -> float:
    """The current balance at the node (A): 0 for a solution."""
    return (u - v_n) / R1 - (v_n - v_c) / R2 - v_n / R3


def exact_capacitor_voltage(t: float) -> float:
    """v_C from 0 at t = 0, with the input stepped at T_SWITCH."""
    v_c_at_switch = thevenin_voltage(U_START) * (1 - math.exp(-T_SWITCH / TAU))
    if t < T_SWITCH:
        return thevenin_voltage(U_START) * (1 - math.exp(-t / TAU))
    v_th = thevenin_voltage(U_SWITCHED)
    return v_th + (v_c_at_switch - v_th) * math.exp(-(t - T_SWITCH) / TAU)


def simulate(fmu, vr, step_size: float) -> list[tuple[float, float, float, float]]:
    """(t, u, v_C, v_n) at every communication point from 0 to STOP.

    The master reads at every communication point, then sets the input (at
    T_SWITCH) and steps, as an FMI 2.0 master does (get, set, step). At
    T_SWITCH the values read are those before the input is set.
    """
    samples = []
    steps = round(STOP / step_size)
    for k in range(steps + 1):
        t = k * step_size
        u, v_c, v_n = fmu.getReal([vr("u"), vr("v_C"), vr("v_n")])
        node, capacitor = fmu.getReal([vr("node_voltage"), vr("capacitor_voltage")])
        assert (node, capacitor) == (v_n, v_c)
        samples.append((t, u, v_c, v_n))
        if k == steps:
            break
        if k == round(T_SWITCH / step_size):
            fmu.setReal([vr("u")], [U_SWITCHED])
        fmu.doStep(currentCommunicationPoint=t, communicationStepSize=step_size)
    return samples


def test_the_analytic_node_voltage_solves_the_algebraic_equation() -> None:
    """The oracle itself: v_n of the formula makes the residual vanish."""
    for u, v_c in [(1.0, 0.0), (3.0, 0.4), (-2.0, 1.5)]:
        assert residual(u, node_voltage(u, v_c), v_c) == pytest.approx(0.0, abs=1e-18)


def test_the_node_voltage_follows_the_input_in_initialization_mode(new_fmu, vr) -> None:
    """In Initialization Mode a master may set and read in turn (FMI 2.0.5,
    section 4.2.4): the node voltage follows every input at once, without a
    step, because the algebraic equation is solved for the current values."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()

    for u, v_c in [(1.0, 0.0), (2.0, 0.0), (-1.0, 0.0), (2.0, 0.6)]:
        fmu.setReal([vr("u"), vr("v_C")], [u, v_c])
        node, v_n = fmu.getReal([vr("node_voltage"), vr("v_n")])
        assert node == v_n
        assert node == pytest.approx(node_voltage(u, v_c), rel=1e-12), (u, v_c)

    fmu.exitInitializationMode()


@pytest.mark.parametrize("step_size", TOLERANCES)
def test_the_voltages_match_the_analytic_solution(
    initialized_fmu, vr, step_size
) -> None:
    """v_C and v_n match the analytic solution at every communication point,
    at the accuracy of RUNGE_KUTTA_4, also after the input steps: the next
    evaluation solves the algebraic equation for the new input."""
    capacitor_tolerance, node_tolerance = TOLERANCES[step_size]

    for t, u, v_c, v_n in simulate(initialized_fmu, vr, step_size):
        exact = exact_capacitor_voltage(t)
        assert v_c == pytest.approx(exact, abs=capacitor_tolerance), t
        assert v_n == pytest.approx(node_voltage(u, exact), abs=node_tolerance), t


@pytest.mark.parametrize("step_size", TOLERANCES)
def test_the_residual_is_below_1e_10_at_every_communication_point(
    initialized_fmu, vr, step_size
) -> None:
    """The node voltage solves the algebraic equation for the published
    capacitor voltage and input (measured: 4e-19 A)."""
    for t, u, v_c, v_n in simulate(initialized_fmu, vr, step_size):
        assert abs(residual(u, v_n, v_c)) <= 1e-10, t


def test_the_node_voltage_starts_from_its_guess(new_fmu, vr) -> None:
    """v_n is published with initial="approx": its start value is a guess,
    which can be set before the initialization and which the solution of the
    algebraic equation replaces."""
    fmu = new_fmu()
    assert fmu.getReal([vr("v_n")])[0] == 0.0  # the start value

    fmu.setReal([vr("v_n")], [0.7])
    assert fmu.getReal([vr("v_n")])[0] == 0.7

    initialize(fmu)

    assert fmu.getReal([vr("v_n")])[0] == pytest.approx(
        node_voltage(U_START, 0.0), rel=1e-12
    )


@pytest.mark.parametrize("resistor", ["R1", "R2", "R3"])
def test_a_zero_resistor_fails_the_initialization(new_fmu, vr, resistor) -> None:
    """The equations divide by every resistor, so 0 (allowed by min = 0) is
    refused when the model starts, by its name: the initialization checks
    the parameters before it solves the algebraic equation."""
    log = []
    fmu = new_fmu(log=log)
    fmu.setReal([vr(resistor)], [0.0])

    with pytest.raises(FMICallException):
        initialize(fmu)

    expected = f"{resistor} must be greater than zero, not 0 Ohm."
    assert any(expected in text for _, _, text in log), log
