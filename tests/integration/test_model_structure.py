"""Model-independent tests of the <ModelStructure> of the modelDescription.xml.

FMI 2.0.5, section 2.2.8:
- <Outputs> is the "Ordered list of all outputs": every variable with
  causality="output", once, in the order of the ScalarVariable indices.
- <InitialUnknowns> is the "Ordered list of all exposed `Unknowns` in
  Initialization Mode": (1) the outputs with initial="approx" or
  "calculated", (2) the calculated parameters and (3) the states and state
  derivatives of <Derivatives> with initial="approx" or "calculated" ("[if a
  Co-Simulation FMU does not define the <Derivatives> element, (3) cannot be
  present]"), without duplicates, in the order of the ScalarVariable indices.
- A missing dependencies attribute: "If not present, it must be assumed
  that the `Unknown` depends on all `Knowns`."

The expected lists are built from these rules, not from the generator.
FMPy's validation compares the set of <InitialUnknowns> only, and neither
list's order or duplicates.
"""

from tests.fmu_helpers import calculated_parameters, variables_with


def indices(model_description, variables) -> list[int]:
    """The ScalarVariable indices (from 1) of the variables, in their order."""
    index = {id(v): k + 1 for k, v in enumerate(model_description.modelVariables)}
    return [index[id(v)] for v in variables]


def listed(unknowns) -> list:
    """The variables of a list of Unknowns, in the order of the list."""
    return [unknown.variable for unknown in unknowns]


def expected_initial_unknowns(model_description) -> list[int]:
    """The ScalarVariable indices that <InitialUnknowns> must list, ascending."""
    variables = [
        v
        for v in variables_with(model_description, "output")
        if v.initial in ("approx", "calculated")
    ]
    variables += calculated_parameters(model_description)
    for derivative in listed(model_description.derivatives):
        variables += [
            v
            for v in (derivative.derivative, derivative)
            if v.initial in ("approx", "calculated")
        ]
    return sorted(set(indices(model_description, variables)))


def names(model_description, positions) -> set[str]:
    return {model_description.modelVariables[k - 1].name for k in positions}


def test_initial_unknowns_are_exactly_the_outputs_and_calculated_parameters(
    model_description,
) -> None:
    found = indices(model_description, listed(model_description.initialUnknowns))
    expected = expected_initial_unknowns(model_description)

    assert names(model_description, found) == names(model_description, expected)
    assert found == expected, "not in ascending order, or listed twice"


def test_initial_unknowns_depend_on_all_knowns(model_description) -> None:
    """No dependencies attribute: which knowns of the initialization (inputs,
    parameters, start values with initial="exact") an initial unknown uses is
    not declared by the model."""
    for unknown in model_description.initialUnknowns:
        assert unknown.dependencies is None, unknown.variable.name


def test_outputs_are_listed_once_in_ascending_order(model_description) -> None:
    found = indices(model_description, listed(model_description.outputs))
    outputs = indices(model_description, variables_with(model_description, "output"))

    assert set(found) == set(outputs)
    assert found == sorted(outputs), "not in ascending order, or listed twice"
