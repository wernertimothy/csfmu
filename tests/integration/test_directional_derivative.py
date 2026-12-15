"""Model-independent tests of fmi2GetDirectionalDerivative.

The derivatives themselves are checked against analytic values by the tests
of pi_controller, rc_network_dae and thermal_mass. Here, for every model: the
capability flag, the exact zeros of the published dependencies, and that a
call changes nothing.

The unknowns and knowns are those of FMI 2.0.5, section 2.1.9: after the
initialization the Real outputs with respect to the Real inputs; in
Initialization Mode the Real initial unknowns with respect to the Real inputs
and the Real variables with initial="exact" (section 2.2.8). The calls follow
the call sequence of section 4.2.4: in Step Complete after fmi2DoStep,
without a set in between.
"""

import pytest

from tests.fmu_helpers import advance, variables_with


def vrs(variables) -> list[int]:
    """The value references of variables."""
    return [v.valueReference for v in variables]


def serialized(fmu) -> bytes:
    """The serialized FMU state, to compare two of them."""
    state = fmu.getFMUstate()
    data = fmu.serializeFMUstate(state)
    fmu.freeFMUstate(state)
    return data


def initial_unknowns(model_description) -> list:
    """The Real initial unknowns: the unknowns of Initialization Mode."""
    return [
        unknown.variable
        for unknown in model_description.initialUnknowns
        if unknown.variable.type == "Real"
    ]


def initialization_knowns(model_description) -> list:
    """The Real inputs and the Real variables with initial="exact": the knowns
    of Initialization Mode."""
    return [
        v
        for v in model_description.modelVariables
        if v.type == "Real" and (v.causality == "input" or v.initial == "exact")
    ]


def test_capability_flag_is_set(model_description) -> None:
    assert model_description.coSimulation.providesDirectionalDerivative


def test_undeclared_dependencies_are_exact_zeros(
    initialized_fmu, model_description
) -> None:
    """After a step, an output gets exactly 0 from every Real input that its
    published dependencies leave out, even if its equation reads the input."""
    inputs = variables_with(model_description, "input", "Real")
    pairs = [
        (unknown.variable, variable)
        for unknown in model_description.outputs
        if unknown.variable.type == "Real" and unknown.dependencies is not None
        for variable in inputs
        if variable not in unknown.dependencies
    ]
    if not pairs:
        pytest.skip("no Real output leaves out a Real input")
    advance(initialized_fmu, 0.01)

    for output, variable in pairs:
        derivative = initialized_fmu.getDirectionalDerivative(
            [output.valueReference], [variable.valueReference], [1.0]
        )[0]
        assert derivative == 0.0, f"d{output.name}/d{variable.name}"


def test_call_after_a_step_changes_nothing(initialized_fmu, model_description) -> None:
    """The FMU state is the same before and after a call over all Real outputs
    and Real inputs."""
    outputs = variables_with(model_description, "output", "Real")
    inputs = variables_with(model_description, "input", "Real")
    if not outputs or not inputs:
        pytest.skip("no Real output or no Real input")
    fmu = initialized_fmu
    advance(fmu, 0.01)
    fmu.getReal(vrs(outputs))  # the outputs are up to date, as the call brings them
    before = serialized(fmu)

    fmu.getDirectionalDerivative(vrs(outputs), vrs(inputs), [1.0] * len(inputs))

    assert serialized(fmu) == before


def test_call_in_initialization_mode_changes_nothing(
    new_fmu, model_description
) -> None:
    """The FMU state is the same before and after a call over all Real initial
    unknowns and all knowns of Initialization Mode, although every known is an
    initialization run of its own."""
    unknowns = initial_unknowns(model_description)
    knowns = initialization_knowns(model_description)
    if not unknowns or not knowns:
        pytest.skip("no Real initial unknown or no known of Initialization Mode")
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.getReal(vrs(unknowns))  # the initialization has run, as the call runs it
    before = serialized(fmu)

    fmu.getDirectionalDerivative(vrs(unknowns), vrs(knowns), [1.0] * len(knowns))

    assert serialized(fmu) == before
