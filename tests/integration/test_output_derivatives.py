"""Model-independent tests of fmi2GetRealOutputDerivatives.

The derivatives themselves are checked against analytic values by the tests
of mass_spring_damper and forced_pt1. Here, for every model: the capability
flag, the order that is refused, and that calls change nothing, neither the
FMU state nor the simulation that follows.

FMI 2.0.5, section 4.2.1: the derivatives of the outputs at the current slave
time, "0 is not allowed"; section 4.3.1: orders up to
maxOutputDerivativeOrder. The calls follow the call sequence of section
4.2.4: in Step Complete after fmi2DoStep, without a set in between.
"""

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import advance, initialize, variables_with

STEP_SIZE = 0.01


def vrs(variables) -> list[int]:
    """The value references of variables."""
    return [v.valueReference for v in variables]


def serialized(fmu) -> bytes:
    """The serialized FMU state, to compare two of them."""
    state = fmu.getFMUstate()
    data = fmu.serializeFMUstate(state)
    fmu.freeFMUstate(state)
    return data


def real_outputs(model_description) -> list[int]:
    """The value references of the Real outputs; skips the test without one."""
    outputs = vrs(variables_with(model_description, "output", "Real"))
    if not outputs:
        pytest.skip("no Real output")
    return outputs


def test_capability_flag_is_one(model_description) -> None:
    assert model_description.coSimulation.maxOutputDerivativeOrder == 1


def test_call_after_a_step_changes_nothing(initialized_fmu, model_description) -> None:
    """The FMU state is the same before and after a call over all Real outputs."""
    outputs = real_outputs(model_description)
    fmu = initialized_fmu
    advance(fmu, STEP_SIZE)
    fmu.getReal(outputs)  # the outputs are up to date, as the call brings them
    before = serialized(fmu)

    fmu.getRealOutputDerivatives(outputs, [1] * len(outputs))

    assert serialized(fmu) == before


def test_calls_between_steps_leave_the_simulation(new_fmu, model_description) -> None:
    """Two FMUs, one asked for the derivatives of all Real outputs after every
    step: their outputs and FMU states stay equal bit for bit."""
    outputs = real_outputs(model_description)
    quiet = initialize(new_fmu())
    asked = initialize(new_fmu())

    for k in range(20):
        asked.getRealOutputDerivatives(outputs, [1] * len(outputs))
        for fmu in (quiet, asked):
            fmu.doStep(
                currentCommunicationPoint=k * STEP_SIZE, communicationStepSize=STEP_SIZE
            )

    assert serialized(asked) == serialized(quiet)
    assert asked.getReal(outputs) == quiet.getReal(outputs)


def test_second_order_is_an_error(initialized_fmu, model_description) -> None:
    """Order 2 is beyond maxOutputDerivativeOrder="1"."""
    outputs = real_outputs(model_description)
    advance(initialized_fmu, STEP_SIZE)

    with pytest.raises(FMICallException):
        initialized_fmu.getRealOutputDerivatives(outputs[:1], [2])
