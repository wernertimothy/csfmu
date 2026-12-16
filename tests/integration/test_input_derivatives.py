"""Model-independent tests of fmi2SetRealInputDerivatives.

The interpolated inputs themselves are checked against analytic values by
the tests of first_order, sampled_pi_plant and pi_controller. Here, for
every model: the capability flag, the order that is refused, that
derivatives of 0 change nothing, that the inputs read the values set after
a step, and that the FMU state keeps the derivatives.

FMI 2.0.5, section 4.2.1: the derivatives of the inputs are set "with
respect to the beginning of a communication time step", and order 0 "is
not allowed"; section 4.3.1: canInterpolateInputs.
"""

import pytest
from fmpy.fmi1 import FMICallException

from tests.fmu_helpers import advance, initialize, variables_with

STEP_SIZE = 0.01

# A derivative small enough to keep every model in its range over a step:
# the inputs move by 1e-4
SLOPE = 0.01


def real_inputs(model_description) -> list[int]:
    """The value references of the Real inputs; skips the test without one."""
    inputs = [
        v.valueReference for v in variables_with(model_description, "input", "Real")
    ]
    if not inputs:
        pytest.skip("no Real input")
    return inputs


def serialized(fmu) -> bytes:
    """The serialized FMU state, to compare two of them."""
    state = fmu.getFMUstate()
    data = fmu.serializeFMUstate(state)
    fmu.freeFMUstate(state)
    return data


def test_capability_flag_is_set(model_description) -> None:
    assert model_description.coSimulation.canInterpolateInputs


def test_order_zero_is_an_error(initialized_fmu, model_description) -> None:
    inputs = real_inputs(model_description)

    with pytest.raises(FMICallException):
        initialized_fmu.setRealInputDerivatives(inputs[:1], [0], [SLOPE])


def test_derivatives_of_zero_change_nothing(new_fmu, model_description) -> None:
    """Two FMUs, one given derivatives of 0 before every step: their FMU
    states stay equal bit for bit."""
    inputs = real_inputs(model_description)
    quiet = initialize(new_fmu("quiet"))
    zero = initialize(new_fmu("zero"))

    for k in range(20):
        zero.setRealInputDerivatives(inputs, [1] * len(inputs), [0.0] * len(inputs))
        for fmu in (quiet, zero):
            fmu.doStep(
                currentCommunicationPoint=k * STEP_SIZE, communicationStepSize=STEP_SIZE
            )

    assert serialized(zero) == serialized(quiet)


def test_inputs_read_the_values_set_after_the_step(
    initialized_fmu, model_description
) -> None:
    inputs = real_inputs(model_description)
    fmu = initialized_fmu
    advance(fmu, STEP_SIZE)
    values = fmu.getReal(inputs)

    fmu.setRealInputDerivatives(inputs, [1] * len(inputs), [SLOPE] * len(inputs))
    fmu.doStep(currentCommunicationPoint=STEP_SIZE, communicationStepSize=STEP_SIZE)

    assert fmu.getReal(inputs) == values


def test_fmu_state_between_set_and_step_repeats_the_step(
    initialized_fmu, model_description
) -> None:
    """The derivatives are part of the FMU state: a state taken between
    fmi2SetRealInputDerivatives and fmi2DoStep repeats the step bit for bit,
    also after serialization, although the step clears the derivatives."""
    inputs = real_inputs(model_description)
    fmu = initialized_fmu
    advance(fmu, STEP_SIZE)
    fmu.setRealInputDerivatives(inputs, [1] * len(inputs), [SLOPE] * len(inputs))
    state = fmu.getFMUstate()
    data = fmu.serializeFMUstate(state)

    fmu.doStep(currentCommunicationPoint=STEP_SIZE, communicationStepSize=STEP_SIZE)
    first = serialized(fmu)

    fmu.setFMUstate(state)
    fmu.doStep(currentCommunicationPoint=STEP_SIZE, communicationStepSize=STEP_SIZE)
    assert serialized(fmu) == first

    restored = fmu.deSerializeFMUstate(data)
    fmu.setFMUstate(restored)
    fmu.doStep(currentCommunicationPoint=STEP_SIZE, communicationStepSize=STEP_SIZE)
    assert serialized(fmu) == first

    fmu.freeFMUstate(state)
    fmu.freeFMUstate(restored)
