"""Tests of the <ModelStructure> of the rc_network_dae model.

    C*dv_C/dt = (v_n - v_C)/R2,  0 = (u - v_n)/R1 - (v_n - v_C)/R2 - v_n/R3

The initial unknowns are the two outputs. Not listed are the state v_C and
the algebraic variable v_n, which is published as a local variable with
initial="approx" (its start value is the guess the first solution starts
from): FMI 2.0.5, section 2.2.8 lists only outputs, calculated parameters
and the states of <Derivatives>, and csfmu publishes no <Derivatives>.
"""


def names(unknowns) -> list[str]:
    return [unknown.variable.name for unknown in unknowns]


def test_initial_unknowns_are_the_outputs(model_description) -> None:
    assert names(model_description.initialUnknowns) == [
        "node_voltage",
        "capacitor_voltage",
    ]


def test_the_algebraic_variable_is_published_but_not_listed(model_description) -> None:
    (v_n,) = [v for v in model_description.modelVariables if v.name == "v_n"]

    assert (v_n.causality, v_n.variability, v_n.initial) == (
        "local",
        "continuous",
        "approx",
    )
    assert "v_n" not in names(model_description.initialUnknowns)
    assert "v_n" not in names(model_description.outputs)
