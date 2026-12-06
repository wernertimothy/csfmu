# Supported models

An FMU built with csfmu contains a continuous-time model that is described by ordinary differential equations, optionally with discrete states that the model updates at periodic sample hits (a sampled-data model, such as a plant under a digital controller), at time events it schedules itself (such as a signal that switches on and off at given times) and at state events, where its state reaches a condition (such as a ball that hits the floor). The FMU integrates the equations itself, so the integration tool only exchanges inputs and outputs at the communication points.

This page describes which models can be written today and lists the demo models of this repository, each of which showcases one feature.

## System class

A model is described by a state equation and an output equation:

```
dx/dt = f(t, x, u)      x: vector of doubles
    y = h(t, x, u)
```

where **t** is the time, **x** are the states, **u** are the inputs and **y** are the outputs. Parameters enter both equations.

- `f` and `h` may be nonlinear.
- `f` may be **stiff**: an implicit integrator steps over its fast dynamics (see [Integration](#integration)).
- A model may have no states at all. It is then a static map `y = h(t, u)`, such as a lookup table.
- `f` and `h` may depend explicitly on time. `model->time` is the time of the integrator stage inside `f` and the communication point inside `h`.
- `h` may use the inputs directly (direct feedthrough). You declare which inputs an output depends on with `.dependsOn`, and the `modelDescription.xml` publishes it.
- A model may be **sampled-data**: it keeps **discrete states** that change only at the sample hits `t_k = sampleOffset + k*sampleTime`, where its discrete update computes them, e.g. a digital controller that samples the plant and holds its control signal until the next sample. Between the hits they are constant, and `f` and `h` read them like parameters.
- A model may have **time events**: switches at times it knows in advance, such as a schedule or a setpoint profile. The model returns the time of its next switch, and its event update runs there: it changes the discrete states (e.g. the position in the schedule), and may also make a state jump (a reset). Both kinds of update can be combined in one model.
- A model may have **state events**: switches where its state reaches a condition, at a time nobody knows in advance, such as an impact, a valve that opens at a pressure or a mode that changes. The model describes each condition by an **event indicator**, a continuous function of the time, the states and the inputs whose sign tells the two sides apart; the FMU finds the time where an indicator changes sides and runs the event update there, which may make a state jump (a ball that bounces back) and change the discrete states (a mode). State events, time events and sample hits can be combined in one model.
- Besides the outputs, `h` may compute **local variables**: values that can be read from outside but are no outputs, such as a heat flow or an error term.
- The initial states are the start values, or the model computes them in its initialization, e.g. a steady state. What the integration tool reads in initialization mode is already initialized, so connected FMUs can find a consistent start together. The initialization can also read **data files** that the FMU carries along (its resources), such as a table. Parameters that follow from other parameters (such as a time constant `R*C`) can be published as **calculated parameters**.

How to write the two equations is explained in [getting started](csfmu_gettingStarted.md#equationsc-or-equationscpp), the discrete update in [Discrete states](csfmu_gettingStarted.md#discrete-states-and-sampled-data-update), the time events in [Time events](csfmu_gettingStarted.md#time-events), the state events in [State events](csfmu_gettingStarted.md#state-events).

## Variables

- **Parameters**, **inputs**, **outputs** and **local variables** can be of type `double`, `int` or `bool`.
- An `int` variable can be published as an **enumeration**: a named set of values (items), of which only the items can be set.
- Parameters can also be **strings** (`char name[MODEL_STRING_SIZE]`), e.g. a file name. A string holds up to 255 bytes of UTF-8 text; a longer text is refused, never cut. String parameters are fixed or tunable like any other parameter and are part of the FMU state.
- Local variables are computed by the output equation and published read-only (`causality="local"`). They are always consistent with the other variables, like outputs.
- Parameters are tunable (they can be changed between simulation steps) or fixed (`.variability = VAR_FIXED`, they can only be set before the simulation starts).
- Calculated parameters are computed from the parameters and published read-only (`causality="calculatedParameter"`). They are consistent with the parameters in every state of the FMU, also during the initialization.
- A state whose start value the model may replace during the initialization is published with `initial="approx"`; it can be set before the initialization starts.
- **States** are of type `double`, because the integrators work on a vector of doubles.
- **Discrete states** can be of type `double`, `int` or `bool`. They are published like the states (`causality="local"`, with `variability="discrete"`), can be set before the simulation starts (with `initial="approx"` only before the initialization) and are part of the FMU state.

## Integration

- The integration method is selected with `.integrator` in the model definition (see `include/integrator.h`). For non-stiff models there are explicit methods: `FORWARD_EULER` and `RUNGE_KUTTA_4` with a fixed step, and `DORMAND_PRINCE_5` with step-size control.
- **Stiff models**, whose fastest dynamics are much faster than the solution they follow (fast reactions, strongly damped components, relaxation oscillations), are integrated with implicit methods, which are stable at any step: `ROS34PW2`, a linearly implicit (Rosenbrock) method of order 3 with step-size control, and `BACKWARD_EULER` with a fixed step, solved by Newton's method. With both, the fast components die out within one step (they are L-stable).
- A model can also bring its own method, for example a Runge-Kutta method given by its Butcher tableau (explicit or diagonally implicit), with or without step-size control, or a Rosenbrock method given by its coefficients (see [getting started](csfmu_gettingStarted.md#how-to-add-your-own-integrator)).
- With a fixed-step method, every communication step is split into equal sub-steps that are not larger than the model's `maxStepSize`. You choose `maxStepSize` small enough for your model to integrate stably, and the integration tool can use any communication step size.
- `DORMAND_PRINCE_5` and `ROS34PW2` follow the **tolerance** of the experiment: they estimate the error of every step and choose the longest step that meets the relative tolerance (from the integration tool, or the model's suggested one), with an absolute tolerance scaled by the nominal value of each state. Their steps are never longer than `maxStepSize` and end at every communication point. Their step size is part of the FMU state, so a restored state continues with the same steps. `BACKWARD_EULER` uses the tolerance to decide when Newton's method has converged.
- In a sampled-data model the integration ends exactly at every sample hit and starts again from there, so no integration step spans a hit, wherever the communication points lie. A fixed-step method divides every part between two hits (or a hit and a communication point) into its own equal sub-steps.
- The same holds for time events: the integration ends exactly at every switch, so a model that switches keeps the accuracy of its integrator instead of an error of the order of the step size.
- State events are located inside the integration step in which an event indicator changes sides: the step is taken again from its start to trial times, with the model's own integrator, until the time of the change is known to within `max(1e-12, 1e-11*|t|)`. The integration ends there and starts again after the event update. An indicator that changes sides and back within one integration step is not seen, so `maxStepSize` bounds the steps.
- Results depend slightly on the communication step size, because each communication step is divided into its own sub-steps. With a fixed-step method, if every communication step is an integer multiple of `maxStepSize`, the sub-step grid is the same however the master groups its steps (up to rounding).
- The **Jacobian** of the state equation, `∂f/∂x`, is available to every integrator that asks for it (the implicit ones do). A model can provide it (`.getJacobian`); otherwise it is computed by finite differences, with increments scaled by the nominal values of the states (see [getting started](csfmu_gettingStarted.md#jacobian-optional)).
- The **time derivative** of the state equation, `∂f/∂t`, which `ROS34PW2` uses for models that depend on time, is available the same way: a model can provide it (`.getTimeDerivative`), or bind the ready-made `zeroTimeDerivative` if its equations do not depend on time (`van_der_pol`, `robertson`); otherwise it is computed by a finite difference in time (see [getting started](csfmu_gettingStarted.md#time-derivative-optional)).

## Interaction with the integration tool

- Inputs are held constant over a communication step (zero-order hold).
- A sample hit at a communication point is processed at the start of the step that begins there, after the integration tool has set the inputs: the outputs read at that point show the values before the update, and the update uses the inputs set there. The sample time is suggested as the step size of the default experiment, since FMI 2.0 has no field for it.
- Time events and state events are processed the same way. An event inside a communication step is processed inside the step, and the integration tool sees its effect at the next communication point. An input or a parameter that the integration tool changes so that an event indicator jumps across its zero is a state event at the start of the next step.
- Outputs always reflect the inputs set last. In initialization mode an integration tool can therefore set inputs and read outputs in turn, e.g. to find a consistent start of FMUs connected in a loop. During the simulation it reads the outputs after `fmi2DoStep`, where outputs with direct feedthrough reflect the inputs held over the step.
- Between steps csfmu also answers a read right after a set with the new inputs, which a standard integration tool does not rely on (FMI 2.0.5, section 4.2.4: no `fmi2GetXXX` after `fmi2SetXXX` without an `fmi2DoStep` in between). This helps when you drive the FMU from your own code.
- The communication step size can change from step to step.
- The FMU state can be saved, restored and serialized, e.g. to repeat a step.
- The FMU finds its data files wherever the integration tool unzips it, also below a path with spaces or non-ASCII characters.
- If a state, a Real output, a Real local variable, a Real discrete state or an event indicator becomes NaN or infinite during a step, or the integrator, the discrete update or the event update cannot complete it (Newton's method does not converge, or the step size would fall below what the time resolves), the FMU discards the step: it returns `fmi2Discard` and is rolled back to the start of the step, so the integration tool can go back to a saved FMU state and continue.

## Demo models

The repository ships demo models, each of which showcases a certain feature. Use them as worked examples for your own model. Every model has its own tests under `tests/models/<model>/`, and some have an animated example under `examples/<model>/` (see the [list of examples](../examples/README.md)).

| Model | Showcases |
|-------|-----------|
| [`first_order`](../src/models/first_order/) | The simplest model: a linear first-order lag, integrated with explicit Euler. It is the default model of the build and the tests. [Example](../examples/first_order/) |
| [`mass_spring_damper`](../src/models/mass_spring_damper/) | A second-order system written as two first-order states. Outputs and states use the same field names, so the states are published under their own names with `STATE_AS`. [Example](../examples/mass_spring_damper/) |
| [`pendulum_on_cart`](../src/models/pendulum_on_cart/) | A nonlinear fourth-order system whose equations are written in C++ (`equations.cpp`). [Example](../examples/pendulum_on_cart/) |
| [`typed_demo`](../src/models/typed_demo/) | `int` and `bool` parameters, inputs and outputs next to `double` ones, and a fixed parameter |
| [`forced_pt1`](../src/models/forced_pt1/) | Explicit time dependence in both equations (`model->time`). The integrator evaluates every stage at its own time |
| [`pi_controller`](../src/models/pi_controller/) | Direct feedthrough (`.dependsOn`): its outputs use the inputs directly. In initialization mode they follow an input as soon as it is set; during the simulation they show the inputs held over the last step |
| [`fault_injection`](../src/models/fault_injection/) | A model without inputs, and a numerical failure on request: the FMU discards the step and rolls back (`fmi2Discard`) |
| [`thermal_mass`](../src/models/thermal_mass/) | A local variable (`Q_loss`, the heat loss to the ambient) that can be read but not set; a calculated parameter (`tau = R*C`); an initialization that can start in steady state (`init_mode`, an enumeration), with a state published as `initial="approx"` |
| [`sampled_pi_plant`](../src/models/sampled_pi_plant/) | A sampled-data model: a first-order plant under a PI controller that samples every 0.1 s (`.discreteUpdate`, `.sampleTime`). The control signal, the controller's sum of errors and a sample counter are discrete states of type `double` and `int`. The result matches the exact discrete recursion for any communication step, whether the communication points fall on the samples or between them |
| [`digital_balancer`](../src/models/digital_balancer/) | A digital controller with discrete states of all three types: an inverted pendulum on a cart, balanced by state feedback at the sample hits. The held force is a `double`, the count of sample hits behind a rate divider (a fixed `int` parameter) an `int`, and a safety switch that turns the motor off for good a `bool`. Run at 50, 10 and 5 Hz, the same controller catches a push twice and loses the pendulum at 5 Hz. [Example](../examples/digital_balancer/) |
| [`step_schedule`](../src/models/step_schedule/) | Time events (`.getNextTimeEvent`, `.eventUpdate`): a first-order lag driven by a pulse that switches on at 0.33 s and off at 1.71 s, off the grid of the integration steps. The position in the schedule is a discrete state, which the initialization sets from the start time. The result matches the exact solution at the accuracy of `RUNGE_KUTTA_4`, whether the switches fall on communication points or between them |
| [`bouncing_ball`](../src/models/bouncing_ball/) | State events (`.getEventIndicators`, `.eventUpdate`): a ball that bounces on a floor, found with the event indicator `z = -h`, and bounced back with a velocity that jumps at every impact. Its impacts come ever faster until the ball comes to rest (`v_min`), before they would accumulate. All 24 impact times (a discrete state records the last one) match the exact ones within 1.5e-9 s, whether one communication step covers all of them or each one lies in its own. [Example](../examples/bouncing_ball/) |
| [`coulomb_oscillator`](../src/models/coulomb_oscillator/) | Mode switching with two event indicators: a mass on a spring with Coulomb friction, whose mode (sliding in either direction, or sticking) is a discrete state. The indicator that ends the current mode depends on the mode: the velocity ends a slip phase, the spring force against the friction force ends sticking. Integrated with `DORMAND_PRINCE_5`, the mass turns every half period at turning points that lose 0.2 each, and sticks for good at 5π s; switch times and turning points follow the tolerance. Lowering the friction while it sticks releases it at the next communication step |
| [`lookup_table_1d`](../src/models/lookup_table_1d/) | A model without states: a static map that interpolates its input in a table (clamped at both ends), with direct feedthrough. The table is a data file of the FMU (`resources/table.csv`), read by the initialization; its name is a String parameter (`table_file`). Before the initialization the output is NaN |
| [`van_der_pol`](../src/models/van_der_pol/) | A nonlinear oscillator that settles on a limit cycle, and is stiff for a large damping parameter (`mu = 1000`): slow phases alternate with fast jumps. Integrated with `ROS34PW2`, which steps through a period of 1614 s in a few thousand steps where an explicit method would need about a million. It provides the Jacobian of its state equation (`.getJacobian`), which is otherwise computed by finite differences. [Example](../examples/van_der_pol/) |
| [`robertson`](../src/models/robertson/) | Robertson's chemical reactions, whose rates differ by nine orders of magnitude: severely stiff, with the invariant `y1 + y2 + y3 = 1`, which `ROS34PW2` keeps to rounding with the analytic Jacobian. A state with a nominal far from 1 (`.nominal = 1e-5` for the concentration of B) |
| [`prothero_robinson`](../src/models/prothero_robinson/) | A stiff model that depends on time and is nonlinear in its state, integrated with `ROS34PW2`. It provides the time derivative of its state equation (`.getTimeDerivative`), which is otherwise computed by a finite difference in time |
| [`autocatalytic_reaction`](../src/models/autocatalytic_reaction/) | A stiff model without a Jacobian of its own: `ROS34PW2` computes it by finite differences of the state equation in every step. In the reaction A + B → 2B a small seed of B turns all of A into B in a sudden burst, and the model is stiff afterwards; the total A + B stays constant to rounding |
| [`second_order_reaction`](../src/models/second_order_reaction/) | A fast second-order reaction, stiff at the start, integrated with `BACKWARD_EULER`: a fixed-step implicit method that solves every step with Newton's method and keeps the concentration positive |
| [`arenstorf_orbit`](../src/models/arenstorf_orbit/) | Step-size control (`DORMAND_PRINCE_5`): a satellite orbit around earth and moon whose steps are short close to the moon and long far out. Its accuracy follows the tolerance the integration tool sets. [Example](../examples/arenstorf_orbit/) |
| [`lorenz_attractor`](../src/models/lorenz_attractor/) | A chaotic model, the model of the [tutorial](csfmu_gettingStarted.md#how-to-add-your-own-model): two starts that differ by 1e-6 end up on different wings of the butterfly-shaped attractor. Start values of states are set by the integration tool like parameters; `DORMAND_PRINCE_5` keeps the numerical error below the difference. [Example](../examples/lorenz_attractor/) |

When the template learns a new kind of model, this page and the list of demo models are extended.
