"""Tests of the <ModelStructure> of the thermal_mass model.

    tau = R*C,  C*dT/dt = P - (T - T_amb)/R,  T_out = T,  Q_loss = (T - T_amb)/R

The initialization computes the calculated parameter tau and the output
T_out: they are the initial unknowns. Not listed are the local variable
Q_loss and the state T. T is published as a local variable with
initial="approx" (the steady-state initialization replaces its start value),
which makes a variable an initial unknown only as a state of <Derivatives>
(FMI 2.0.5, section 2.2.8), and csfmu publishes no <Derivatives>.
"""


def names(unknowns) -> list[str]:
    return [unknown.variable.name for unknown in unknowns]


def test_initial_unknowns_are_tau_and_the_output(model_description) -> None:
    assert names(model_description.initialUnknowns) == ["tau", "T_out"]


def test_the_output_depends_on_no_input_at_the_communication_points_but_initially_on_all_knowns(
    model_description,
) -> None:
    """T_out = T reads no input in a step (<Outputs>: dependencies=""). In
    the initialization it depends on P, T_amb, R, init_mode and the start
    value of T (steady state T = T_amb + R*P), which no declaration of the
    model describes: <InitialUnknowns> publish no dependencies, "depends on
    all knowns"."""
    (output,) = model_description.outputs
    (initial,) = [
        u for u in model_description.initialUnknowns if u.variable.name == "T_out"
    ]

    assert output.dependencies == []
    assert initial.dependencies is None
