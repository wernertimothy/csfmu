"""Tests of the directional derivatives of the rc_network_dae model.

    C*dv_C/dt = (v_n - v_C)/R2
            0 = (u - v_n)/R1 - (v_n - v_C)/R2 - i3(v_n)

The node voltage v_n follows the source u at once, through the algebraic
equation: d(v_n)/du = (1/R1)/(1/R1 + 1/R2 + di3/dv_n), the voltage divider
1/3 for i3 = v_n/R3 with equal resistors, and with the diode
di3/dv_n = I_s/V_T*exp(v_n/V_T). The capacitor voltage is a state, so after
the initialization it does not depend on u at all (dependsOn ""), exactly.

In Initialization Mode the parameters and the state v_C (initial="exact")
are knowns too. For the linear network
v_n = (u/R1 + v_C/R2)/G with G = 1/R1 + 1/R2 + 1/R3, so d(v_n)/dv_C = 1/3 and
d(v_n)/dR1 = -(u - v_n)/(R1^2*G).

The FMU computes them by forward differences. After the initialization the
algebraic equation is solved once, at the unperturbed point, and a perturbed
input moves v_n by its linear response; in Initialization Mode every
difference goes through a whole initialization, and with it through a
solution of the algebraic equation. Measured: at most 5.7e-9 for the linear
network (2.5e-9 for d(v_n)/du and 1.2e-9 for d(v_n)/dv_C in Initialization
Mode, 9.3e-9 relative for d(v_n)/dR1), and up to 1.4e-7 relative through the
diode: it holds the node near its forward voltage, so the slope is small
(0.0056 at 5 V), and the rounding of v_n divided by the increment of u, about
sqrt(eps)*|v_n|/|u|, is a larger part of it.
"""

import math

import pytest

from tests.fmu_helpers import initialize

R = 1000.0  # R1 = R2 = R3
I_S, V_T = 1e-12, 0.025
STEP = 0.1

LINEAR_TOLERANCE = 3e-8
PARAMETER_TOLERANCE = 5e-8  # relative
DIODE_TOLERANCE = 2.5e-6  # relative


def derivative(fmu, vr, unknown: str, known: str) -> float:
    """d(unknown)/d(known), seed 1."""
    return fmu.getDirectionalDerivative([vr(unknown)], [vr(known)], [1.0])[0]


def test_node_voltage_follows_the_source_with_the_voltage_divider(
    initialized_fmu, vr
) -> None:
    """d(v_n)/du = (1/R1)/(1/R1 + 1/R2 + 1/R3) = 1/3 at every communication
    point, while the capacitor charges and the source changes; the capacitor
    voltage does not depend on u, exactly.

    Each derivative is asked after fmi2DoStep, before the next set (FMI 2.0.5,
    section 4.2.4).
    """
    fmu = initialized_fmu
    divider = (1.0 / R) / (3.0 / R)
    for k in range(30):
        fmu.doStep(currentCommunicationPoint=k * STEP, communicationStepSize=STEP)

        assert derivative(fmu, vr, "node_voltage", "u") == pytest.approx(
            divider, abs=LINEAR_TOLERANCE
        )
        assert derivative(fmu, vr, "capacitor_voltage", "u") == 0.0

        fmu.setReal([vr("u")], [1.0 + 0.5 * k])


def test_node_voltage_follows_the_source_through_the_diode(new_fmu, vr) -> None:
    """d(v_n)/du = (1/R1)/(1/R1 + 1/R2 + g_d), g_d = I_s/V_T*exp(v_n/V_T),
    at the v_n the FMU reports, before and after the source steps from 1 to 5 V."""
    fmu = new_fmu()
    fmu.setBoolean([vr("use_diode")], [True])
    initialize(fmu)

    for k in range(30):
        fmu.doStep(currentCommunicationPoint=k * STEP, communicationStepSize=STEP)

        v_n = fmu.getReal([vr("node_voltage")])[0]
        g_d = I_S / V_T * math.exp(v_n / V_T)
        expected = (1.0 / R) / (2.0 / R + g_d)
        assert derivative(fmu, vr, "node_voltage", "u") == pytest.approx(
            expected, rel=DIODE_TOLERANCE
        ), f"t = {(k + 1) * STEP}"

        if k == 10:
            fmu.setReal([vr("u")], [5.0])


def test_initialization_mode_differentiates_by_the_state_and_the_parameters(
    new_fmu, vr
) -> None:
    """At u = 1 and v_C = 0: v_n = 1/3, d(v_n)/dv_C = 1/3,
    d(capacitor_voltage)/dv_C = 1 and d(v_n)/dR1 = -(u - v_n)/(R1^2*G)."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    u, v_n, conductance = 1.0, 1.0 / 3.0, 3.0 / R

    assert derivative(fmu, vr, "node_voltage", "u") == pytest.approx(
        1.0 / 3.0, abs=LINEAR_TOLERANCE
    )
    assert derivative(fmu, vr, "node_voltage", "v_C") == pytest.approx(
        1.0 / 3.0, abs=LINEAR_TOLERANCE
    )
    assert derivative(fmu, vr, "capacitor_voltage", "v_C") == pytest.approx(
        1.0, abs=LINEAR_TOLERANCE
    )
    expected = -(u - v_n) / (R**2 * conductance)
    assert derivative(fmu, vr, "node_voltage", "R1") == pytest.approx(
        expected, rel=PARAMETER_TOLERANCE
    )


def test_asking_for_derivatives_leaves_the_trajectory(new_fmu, vr) -> None:
    """Two FMUs with the diode, one asked for d(v_n)/du at every communication
    point, step to the same values bit for bit: the call restores the node
    voltage the next solution starts from."""
    quiet, asked = new_fmu("quiet"), new_fmu("asked")
    for fmu in (quiet, asked):
        fmu.setBoolean([vr("use_diode")], [True])
        initialize(fmu)

    for k in range(20):
        derivative(asked, vr, "node_voltage", "u")
        for fmu in (quiet, asked):
            fmu.doStep(currentCommunicationPoint=k * STEP, communicationStepSize=STEP)
            if k == 5:
                fmu.setReal([vr("u")], [5.0])
        names = [vr("node_voltage"), vr("capacitor_voltage"), vr("v_n")]
        assert asked.getReal(names) == quiet.getReal(names), f"t = {(k + 1) * STEP}"
