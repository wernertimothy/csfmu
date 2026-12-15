"""Tests of the directional derivatives of the thermal_mass model in
Initialization Mode and after it.

    tau = R*C                             (calculated parameter)
    init_mode = steady_state: T(0) = T_amb + R*P
    T_out = T                             (dependsOn "": no input acts on it at once)

In Initialization Mode the initial unknowns are T_out and the calculated
parameter tau, the knowns the input P and the parameters (FMI 2.0.5, section
2.2.8). With init_mode = steady_state the initialization computes T from P,
so dT_out/dP = R there. After the initialization T is a state, and T_out does
not depend on P at once: the derivative is exactly 0, as the dependencies of
<Outputs> say. <InitialUnknowns> publish no dependencies: they depend on all
knowns.

Measured: exact for dT_out/dP, dT_out/dT_amb and dtau/dC; 3.7e-9 relative
for dT_out/dR and dtau/dR.
"""

import pytest
from fmpy.fmi1 import FMICallException

STEADY_STATE = 2
POWER = 500.0
R, C = 0.1, 1000.0
TOLERANCE = 2e-8  # relative


def derivative(fmu, vr, unknown: str, known: str) -> float:
    """d(unknown)/d(known), seed 1."""
    return fmu.getDirectionalDerivative([vr(unknown)], [vr(known)], [1.0])[0]


@pytest.fixture
def steady_state_fmu(new_fmu, vr):
    """An FMU in Initialization Mode with init_mode = steady_state and P = 500 W."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.setInteger([vr("init_mode")], [STEADY_STATE])
    fmu.enterInitializationMode()
    fmu.setReal([vr("P")], [POWER])
    return fmu


def test_temperature_follows_the_power_through_the_initialization(
    steady_state_fmu, vr
) -> None:
    """T(0) = T_amb + R*P: dT_out/dP = R, dT_out/dT_amb = 1, dT_out/dR = P."""
    fmu = steady_state_fmu

    assert derivative(fmu, vr, "T_out", "P") == pytest.approx(R, rel=TOLERANCE)
    assert derivative(fmu, vr, "T_out", "T_amb") == pytest.approx(1.0, rel=TOLERANCE)
    assert derivative(fmu, vr, "T_out", "R") == pytest.approx(POWER, rel=TOLERANCE)
    assert derivative(fmu, vr, "T_out", "C") == 0.0


def test_calculated_parameter_follows_its_parameters(steady_state_fmu, vr) -> None:
    """tau = R*C: dtau/dR = C, dtau/dC = R, and the input does not act on it."""
    fmu = steady_state_fmu

    assert derivative(fmu, vr, "tau", "R") == pytest.approx(C, rel=TOLERANCE)
    assert derivative(fmu, vr, "tau", "C") == pytest.approx(R, rel=TOLERANCE)
    assert derivative(fmu, vr, "tau", "P") == 0.0


def test_after_the_initialization_the_power_does_not_act_at_once(
    steady_state_fmu, vr
) -> None:
    """dT_out/dP = 0 exactly after fmi2ExitInitializationMode and after a step:
    the derivatives of the two modes differ, as the initialization computes T
    from P, while afterwards P changes T only by integration."""
    fmu = steady_state_fmu
    fmu.exitInitializationMode()
    assert derivative(fmu, vr, "T_out", "P") == 0.0

    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=2.5)
    assert derivative(fmu, vr, "T_out", "P") == 0.0


def test_state_that_the_initialization_computes_is_no_known(
    steady_state_fmu, vr
) -> None:
    """T has initial="approx": its start value is a guess, not a known of
    Initialization Mode (FMI 2.0.5, section 2.2.8)."""
    with pytest.raises(FMICallException):
        derivative(steady_state_fmu, vr, "T_out", "T")
