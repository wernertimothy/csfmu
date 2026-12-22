# Getting started with csfmu

**Welcome.**

This overview will give you all information necessary to start implementing your own model equations, compile it to an FMU and test it, using this template.

The Project is structured as follows.

## The Folders

  | Directory | Contents |
  |-----------|----------|
  | `docs/` | References and documentation |
  | `examples/` | Examples, one folder per demo model (see note below) |
  | `external/` | Third-party dependencies (FMI headers, Unity) |
  | `include/` | Project header files |
  | `scripts/` | Build and packaging scripts |
  | `src/` | Core FMU and model-interface implementation |
  | `src/models/` | **Model implementations (this is where you will add your model)** |
  | `tests/` | Unit and integration tests |

**Note on examples:** Every example lives in `examples/<model>/`: a script that simulates the model's FMU with fmpy and shows it as an animation, and a README that explains what it showcases and how the model is built (see the [list of examples](../examples/README.md)). The animations are also saved in `docs/figures/`. `examples/first_order/` also holds two C programs, which only build when `-DMODEL=first_order` is selected: `example_model.c` simulates the model without FMI, calling `simulateTo()` (`include/simulation.h`), which advances the model exactly as the FMU does in `fmi2DoStep`; `example_fmu.c` runs the FMU through the FMI 2.0 functions.

## Core principle of csfmu

This template is offering an expandable library of models with minimum restrictive implementation specifications alongside a model independent fmi implementation.

The two sides are kept apart by one idea: **a model describes its variables once, in a plain C table.**

* The **model** knows nothing about FMI. It declares its parameters, inputs, outputs and states as ordinary C structs and lists them in a table (name, start value, unit, ...).
* The **FMI implementation** knows nothing about the model. It finds every variable through that table.
* The **`modelDescription.xml`** is generated from the same table during the build. You never write it by hand, and you never deal with value references.

As a consequence there are no ordering rules: variables can be declared in any order and can be of type `double`, `int` or `bool`, and parameters can also be strings.

Which systems a model can describe, and a demo model for each feature, is listed in [supported models](csfmu_supportedModels.md).

## How to Build the FMU

Run the following to build a specific **model_name**, which needs to match a folder name under `src/models`.
For example if you want to build the **first_order** model and package the fmu to a folder called `fmus` inside the root, run

```bash
rm -rf build
mkdir -p build && cd build
cmake -DMODEL=first_order -DFMU_OUTPUT_DIR=../fmus ..
cmake --build .
```

The FMU is built optimized (build type `Release`). For a debug build add `-DCMAKE_BUILD_TYPE=Debug` to the first `cmake` call.

Or let the project manager do it, which builds in `build/first_order/` and places the FMU at `build/first_order.fmu`:

```bash
uv run csfmu build first_order
```

To run the FMU and record its trajectory as CSV, use `uv run csfmu simulate first_order` (see [simulation](csfmu_simulation.md)).

## How to add your own Model

A model is a folder `src/models/<name>` with three files. This tutorial walks through the **lorenz_attractor** model, the famous chaotic system of E. N. Lorenz, which lives in [`src/models/lorenz_attractor`](../src/models/lorenz_attractor/): every piece of code below is taken from its files (its [example](../examples/lorenz_attractor/) shows what it does). To start a model of your own, pick a **name** and create its folder with the three files:

| File | Content |
|------|-------------|
| **variables.h** | The variables of your model as C structs, and the declarations of your equations |
| **variables.c** | The table of published variables and the model definition (always a C file) |
| **equations.c** or **equations.cpp** | The state and output equations, that describe your model (C or C++) |
| **resources/** (optional) | Data files of your model, such as tables, which the FMU carries along (see [Resources](#resources)) |

That is all. You do not have to touch any other file of the project: a model is picked up by `-DMODEL=<name>`, e.g. `-DMODEL=lorenz_attractor`.

**Tip:** `uv run csfmu new <name>` creates the folder and all three files for you, filled with a simple integrator that builds and passes the tests right away. Add `--cpp` to get the equations in C++, or `--bare` to get an empty skeleton of every part a model can have, instead of the integrator. See [the project manager](csfmu_cli.md) for details.

The build system auto-detects whether your model uses C or C++ based on the file extension. If `equations.cpp` exists it will be compiled with the C++ compiler; otherwise `equations.c` is used.

Let's take a look at these files one by one in detail.

---

### `variables.h`

This header declares the storage of your model as plain structs. The struct names are fixed, the fields are up to you:

| Struct | Content | Allowed field types |
|--------|---------|---------------------|
| `Params` | Model parameters, and the parameters your model calculates from them (see [Initialization](#initialization)) | `double`, `int`, `bool`, and `char name[MODEL_STRING_SIZE]` for a string (see [String parameters](#string-parameters)) |
| `Inputs` | Input signals | `double`, `int`, `bool` |
| `Outputs` | Output signals | `double`, `int`, `bool` |
| `Locals` | Computed values that can be read from outside, but are no outputs (see [Local variables](#local-variables)) | `double`, `int`, `bool` |
| `States` | Continuous states | `double` only |
| `Algebraics` | Algebraic variables, solved from algebraic equations (see [Algebraic equations](#algebraic-equations)) | `double` only |
| `DiscreteStates` | Values that change only at the sample hits of a sampled-data model (see [Discrete states](#discrete-states-and-sampled-data-update)) or at the events of the model (see [Time events](#time-events) and [State events](#state-events)) | `double`, `int`, `bool` |
| `Internals` | Memory of the model that is not published (see [below](#internals)) | Plain values and fixed-size arrays |

Leave out a struct your model does not need (the Lorenz attractor has no inputs).

```c
#ifndef LORENZ_ATTRACTOR_VARIABLES_H
#define LORENZ_ATTRACTOR_VARIABLES_H

#include "model.h"

/* parameters */
typedef struct {
    double sigma;  /* Prandtl number */
    double rho;    /* Rayleigh number */
    double beta;   /* geometric factor */
} Params;

/* outputs */
typedef struct {
    double x;
    double y;
    double z;
} Outputs;

/* continuous states (doubles only) */
typedef struct {
    double x;
    double y;
    double z;
} States;

#ifdef __cplusplus
extern "C" {
#endif

/* state equation */
void lorenzAttractor(modelInstance* model);

/* output equation */
void lorenzAttractorOutputs(modelInstance* model);

#ifdef __cplusplus
}
#endif

#endif
```

#### Internals

`Internals` holds memory that your model needs but does not publish: the integration tool can neither read nor set it, and it does not appear in the `modelDescription.xml`. Declare the struct in `variables.h` and give its size in the model definition with `.sizeOfInternals = sizeof(Internals)`.

```c
/* internals (not published) */
typedef struct {
    double table[256];  /* plain values and fixed-size arrays */
    int    count;
} Internals;
```

- The internals are zero when the FMU is instantiated and after a reset. They have no start values, since they are not listed in the variable table.
- The internals are part of the FMU state: saving, restoring and serializing the FMU state include them, and a discarded step rolls them back together with the states. They are copied byte by byte, so they hold plain values and fixed-size arrays and no pointers: a pointer would be copied, but not the memory it points to.
- The state and output equations only read `model->internals`. The integrator may call them any number of times per step, so a value written there would depend on the integrator.

---

### `equations.c` (or `equations.cpp`)

In this file you should implement two functions, the models **state equations** and **output equation**.

#### State Equation

This template assumes that your model can be represented as a potentially nonlinear differential equation, such that the derivatives of the states can be computed by a function **dx=f(t,x,u)**, where **dx** are the state derivatives with respect to time **t**, **x** are the states and **u** are the inputs to the model.
**f** is the state equation you have to implement here (see [supported models](csfmu_supportedModels.md) for the class of systems it can describe).
It can have any name.
The signature of the function is
```c
void whateverTheName(modelInstance* model);
```
The model instance gives you access to the storage of your model:

| Member | Type | Content |
|--------|------|---------|
| `model->time` | `double` | the current time **t** |
| `model->relTol` | `double` | the relative tolerance of the experiment (read-only; `DORMAND_PRINCE_5` chooses its step size from it) |
| `model->params` | `void*` | your `Params` struct |
| `model->inputs` | `void*` | your `Inputs` struct |
| `model->outputs` | `void*` | your `Outputs` struct |
| `model->locals` | `void*` | your `Locals` struct (computed by the output equation, see [Local variables](#local-variables)) |
| `model->internals` | `void*` | your `Internals` struct (read-only in the equations, see [Internals](#internals)) |
| `model->resourcePath` | `char*` | the folder of your data files, ending with `/` (read it in the initialization, see [Resources](#resources)) |
| `model->states` | `double*` | the state vector |
| `model->stateDerivatives` | `double*` | the state derivatives, same layout as the states |

For a time-varying model read **t** from `model->time`, e.g. `double t = model->time;`. The integrator sets it to the time of every stage it evaluates, so you never compute it yourself. The output equation sees the time of the communication point.

The state vector is an array of doubles, because that is what the numerical integrators work on. Your `States` struct consists only of doubles, so it can be used as a view on that array that gives every entry a name. This is the one place where a cast is needed.

Here is the state equation of the **lorenz_attractor** (`equations.c`, which also documents the equations in a comment above each function):

```c
#include "variables.h"

void lorenzAttractor(modelInstance* model)
{
    const Params* p  = model->params;
    const States* x  = (const States*)model->states;
    States*       dx = (States*)model->stateDerivatives;

    dx->x = p->sigma * (x->y - x->x);
    dx->y = x->x * (p->rho - x->z) - x->y;
    dx->z = x->x * x->y - p->beta * x->z;
}
```

**A model without states** is a static map **y = h(t, u)**, e.g. a lookup table. Leave out the `States` struct and `.numberOfStates`, and still give a state equation (it has nothing to compute) and an integrator: the FMU then only advances the time in a step. The output equation does all the work. See `src/models/lookup_table_1d`.

#### When the Integration Fails

After every integration sub-step the FMU checks whether a state has become NaN or infinite, and after the last sub-step it checks the Real outputs and the Real local variables the same way. If one of them is not finite, the integration has failed: the FMU puts the model back to the start of the communication step and returns `fmi2Discard`. The master can then go back to a saved FMU state and try again, without having to reset the FMU (see [Discarded Steps](csfmu_fmi2Reference.md#discarded-steps)).

So a state equation that cannot be evaluated at some point (e.g. outside the range where it is defined) can return `NAN` from `<math.h>` for a derivative. The step is then discarded and the master is told why. The `fault_injection` model does exactly this on purpose, to test the protocol:

```c
if (p->fail && model->time >= p->t_fail) {
    dx->x = NAN;               /* step will be discarded */
} else {
    dx->x = -x->x / p->tau;
}
```

The output equation may return `NAN` too, for an output or a local variable, which discards the step in the same way. This also works for a model without states. Values that the master reads with `fmi2GetReal` between steps (e.g. right after setting an input) are not checked; the next step discards.

The integrators discard a step for their own reasons too: `BACKWARD_EULER` when Newton's method does not converge within 10 iterations, `ROS34PW2_FIXED` and `LINEARLY_IMPLICIT_EULER` when the matrix of their linear systems is singular, and the methods with step-size control (`DORMAND_PRINCE_5`, `ROS34PW2`) when the step they need falls below what the time can resolve. A shorter communication step may then succeed (see [Choosing the integrator](#choosing-the-integrator)).

#### Jacobian (optional)

The **Jacobian** of the state equation is the matrix of its partial derivatives with respect to the states, **J = ∂f/∂x**. Integration methods for stiff systems need it in every step; an integrator gets it with `evaluateJacobian(model)` (`include/evaluate.h`). You can provide it as a third function, with any name:
```c
void whateverTheJacobian(modelInstance* model);
```
It writes the derivatives at `model->time`, the current states and the current inputs into `model->jacobian`, row by row: `model->jacobian[i*nx + j]` is **∂f_i/∂x_j**, where `nx` is the number of states and `i`, `j` count the entries of the state vector from 0. Here is the Jacobian of the **van_der_pol** model (`dx1/dt = x2`, `dx2/dt = mu*(1 - x1^2)*x2 - x1`):

```c
void vanDerPolJacobian(modelInstance* model) {
  const Params* p = model->params;
  const States* x = (const States*)model->states;
  double*       J = model->jacobian;

  J[0] = 0.0;                                 /* df1/dx1 */
  J[1] = 1.0;                                 /* df1/dx2 */
  J[2] = -2.0 * p->mu * x->x1 * x->x2 - 1.0;  /* df2/dx1 */
  J[3] = p->mu * (1.0 - x->x1 * x->x1);       /* df2/dx2 */
}
```

Bind it with `.getJacobian` in the [model definition](#the-model-definition). It must be the derivative of your state equation, so change the two together.

For a model with [algebraic equations](#algebraic-equations) or a [mass matrix](#mass-matrix), your Jacobian is the partial derivative of what your state equation computes, with the algebraic variables held fixed (the right-hand side `f` with a mass matrix). The FMU adds the rest of the Jacobian of the solved derivatives itself: the part through the algebraic variables, which move with the states along the algebraic equations, and that of `M⁻¹`. It adds them by finite differences, one evaluation of the residuals and of your state equation or the mass matrix per state, so your own Jacobian saves less there than in a model without them. Without a Jacobian of your own, the finite differences give the whole of it.

**Without a Jacobian of your own**, as in the **autocatalytic_reaction** model, it is computed by finite differences of the state equation: once more per state, with that state moved by the increment `sqrt(eps) * max(|x_i|, nominal_i)`, where `eps` is the machine precision (about 2.2e-16). The result is accurate to about `1e-8` relative to its largest entry. The **nominal** of a state is its typical magnitude, `.nominal` in the [variable table](#the-variable-table), and 1 if you set none. Set it for a state whose size is far from 1, e.g. `.nominal = 300.0` for a temperature in kelvin. A nominal must be greater than 0; the build refuses a negative one.

#### Time derivative (optional)

The **time derivative** of the state equation is its partial derivative with respect to the time, with the states and inputs held fixed, **∂f/∂t**. It is 0 for a model whose equations do not use `model->time`. The linearly implicit integrators (`ROS34PW2`, `ROS34PW2_FIXED`, `LINEARLY_IMPLICIT_EULER`) need it in every step, next to the Jacobian; an integrator gets it with `evaluateTimeDerivative(model)` (`include/evaluate.h`). You can provide it as a function, with any name:
```c
void whateverTheTimeDerivative(modelInstance* model);
```
It writes the derivatives at `model->time`, the current states and the current inputs into `model->timeDerivative`: `model->timeDerivative[i]` is **∂f_i/∂t**. Here is the time derivative of the **prothero_robinson** model (`dx/dt = -k*(d + c*d^3) + omega*cos(omega*t)` with `d = x - sin(omega*t)`; `d` depends on the time too):

```c
void protheroRobinsonTimeDerivative(modelInstance* model) {
  const Params* p    = model->params;
  const States* x    = (const States*)model->states;
  double*       dfdt = model->timeDerivative;
  double        t    = model->time;

  double d = x->x - sin(p->omega * t);
  dfdt[0] = p->k * (1.0 + 3.0 * p->c * d * d) * p->omega * cos(p->omega * t)
          - p->omega * p->omega * sin(p->omega * t);
}
```

Bind it with `.getTimeDerivative` in the [model definition](#the-model-definition). It must be the derivative of your state equation, so change the two together. If your equations do not depend on the time, bind the ready-made `zeroTimeDerivative` (`include/evaluate.h`), as **van_der_pol** and **robertson** do: `.getTimeDerivative = zeroTimeDerivative`. A function that writes 0 is only right then.

It stays the derivative at fixed inputs also when the integration tool sets the time derivatives of the inputs (`fmi2SetRealInputDerivatives`), so that they move over the step: the FMU adds their part, `∂f/∂u·du/dt`, itself, by one more evaluation of your state equation per step while they move (see the [reference](csfmu_fmi2Reference.md#fmi2setrealinputderivatives)).

**Without a time derivative of your own**, it is computed by a finite difference in time: the state equation is evaluated once more per step, at the time moved by `sqrt(eps * max(|t|, 1e-5))`, with the inputs moved to that time if they move over the step. For the integrator this is as good as the exact derivative (on `prothero_robinson` both give the same accuracy and the same steps); your own saves the evaluation. For a model that does not depend on the time, the result is exactly 0, which `zeroTimeDerivative` gives without the evaluation; also with [algebraic equations](#algebraic-equations) and a [mass matrix](#mass-matrix) that do not depend on the time either. For a model with algebraic equations or a mass matrix, your own time derivative is the partial derivative with the algebraic variables held fixed too (of the right-hand side `f` with a mass matrix), and the FMU adds the rest as for the [Jacobian](#jacobian-optional).

#### Output Equation

You can define your outputs and calculate them using an output equation **y=h(t,x,u)**.
The equation can have any name.
```c
void whateverAnothername(modelInstance* model);
```
and it should calculate all outputs and write them to your `Outputs` struct, and all [local variables](#local-variables) into your `Locals` struct.

Here is the output equation of the lorenz_attractor, which publishes all three states as outputs:

```c
void lorenzAttractorOutputs(modelInstance* model)
{
    const States* x   = (const States*)model->states;
    Outputs*      out = model->outputs;

    out->x = x->x;
    out->y = x->y;
    out->z = x->z;
}
```

The output equation does not read `model->stateDerivatives`: the FMU does not evaluate the state equation for the outputs, so the vector holds whatever the integrator left there (with `RUNGE_KUTTA_4` its last stage, not the derivatives at the communication point), and it does not follow an input that is set after the step. An output that is a derivative, such as an acceleration, computes it with a helper function that the state equation calls too (as `heatLoss` in [Local variables](#local-variables)).

The time derivative of every real output, which an integration tool can ask for to extrapolate it between communication points (`fmi2GetRealOutputDerivatives`), needs no function of yours: the FMU computes it from your output and state equations, in time and along the state derivatives (see the [reference](csfmu_fmi2Reference.md#fmi2getrealoutputderivatives)).

#### Directional derivative of the outputs (optional)

An integration tool that solves an algebraic loop between FMUs asks for the partial derivatives of the outputs with respect to the inputs, **∂h/∂u**, along a direction (`fmi2GetDirectionalDerivative`, see the [reference](csfmu_fmi2Reference.md#fmi2getdirectionalderivative)). The FMU computes them by finite differences of your output equation: one evaluation at the current values and one more per input, with that input moved by `sqrt(eps) * max(|u_j|, nominal_j)`. You can provide them as a function, with any name:
```c
void whateverTheOutputDirectionalDerivative(modelInstance* model);
```
It reads a direction `du` of the inputs from `model->inputDirection`, an `Inputs` struct, and writes `dy = ∂h/∂u · du` into `model->outputDirectionalDerivative`, an `Outputs` struct: for every real output, its change per unit step along `du`. The FMU calls it once per request, however many inputs the request moves. Here is the one of the **pi_controller** model (`e = r - y_m`, `u = Kp*e + Ki*x_I`):

```c
void piControllerOutputDirectionalDerivative(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* du = model->inputDirection;
    Outputs*      dy = model->outputDirectionalDerivative;

    dy->e = du->r - du->y_m;
    dy->u = p->Kp * dy->e;
}
```

Bind it with `.getOutputDirectionalDerivative` in the [model definition](#the-model-definition). With it, the derivatives of `pi_controller` are exactly its gains, `du/dr = Kp` and `du/dy_m = -Kp`; `tests/models/pi_controller/test_directional_derivative.py` checks them. It must be the derivative of your output equation, so change the two together:

- It writes every real output. An output gets exactly 0 from an input it does not declare in `.dependsOn` (see [Direct feedthrough](#direct-feedthrough)), so that the dependencies the FMU publishes hold.
- It reads what the output equation reads and the direction, never the outputs themselves, and changes nothing else.
- For a model with [algebraic equations](#algebraic-equations), it is the partial derivative with the algebraic variables held fixed, as for the [Jacobian](#jacobian-optional). The FMU solves the algebraic equations at the current values before it calls the function, and adds the part through the algebraic variables, which move with the inputs, by finite differences: one evaluation of the residuals and of your output equation per input the direction moves, added to the outputs that declare that input.
- It is used after the initialization. In initialization mode an integration tool may also ask for the derivatives with respect to the parameters and the start values, through your [initialize function](#initialization), so the FMU computes all of them by finite differences there.

#### Local variables

Some values are worth looking at, but are no signal another model connects to: a heat flow, an error term, an intermediate result. Declare them in a struct `Locals` and compute them in the output equation, together with the outputs. They are published with `causality="local"`: the integration tool can read and plot them, but it can never set them, and they do not appear in the `ModelStructure`.

The `thermal_mass` model (`src/models/thermal_mass/`) publishes its heat loss this way:

```c
/* variables.h */
typedef struct {
    double Q_loss;  /* heat flow from the mass to the ambient */
} Locals;

/* equations.c */
static double heatLoss(const Params* p, const States* x)
{
    return (x->T - p->T_amb) / p->R;
}

void thermalMassSystem(modelInstance* model)
{
    ...
    dx->T = (in->P - heatLoss(p, x)) / p->C;
}

void thermalMassOutputs(modelInstance* model)
{
    ...
    out->T_out     = x->T;
    locals->Q_loss = heatLoss(p, x);
}
```

The output equation runs at the communication points and whenever a variable was set since, so local variables are always consistent with the other variables, exactly like outputs. It does not run at the stages of the integrator, so the state equation never reads `model->locals`: a term that both equations need goes into a helper function, as `heatLoss` above.

#### Initialization

Two optional functions let your model prepare a simulation. You list them in the model definition (`.calculateParameters` and `.initialize`) next to your two equations.

**Calculated parameters** are values that follow from the parameters, such as a time constant `tau = R*C`. Declare them as fields of `Params` with `CALCULATED_PARAM(field)` and compute them in a function that reads nothing but the parameters:

```c
/* variables.c */
{ CALCULATED_PARAM(tau), .unit = "s", .variability = VAR_FIXED, .description = "Time constant tau = R*C" },

/* equations.c */
void thermalMassParameters(modelInstance* model)
{
    Params* p = model->params;
    p->tau = p->R * p->C;
}
```

The FMU calls it whenever a parameter may have changed: before a variable is read after a set, before the initialization, and at the start of a step after a set. So `tau` is always consistent with `R` and `C`, also while the integration tool is still setting them, and your equations can read `p->tau` like any parameter. The integration tool can read a calculated parameter, but never set it. Give it `.variability = VAR_FIXED` if it only depends on fixed parameters, otherwise leave the default `VAR_TUNABLE`.

**The initialize function** computes the start of the simulation from the current parameters and inputs: it runs after the start values and parameters are set and the calculated parameters are computed, and before the outputs of the first communication point. It can set initial states that the model computes itself, such as a steady state, and the [internals](#internals). It returns `SIM_OK`, or explains with `modelError` why the model cannot start:

```c
simStatus thermalMassInitialize(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    States*       x  = (States*)model->states;

    if (!(p->R > 0.0) || !(p->C > 0.0)) {       /* the equations divide by R and C */
        return modelError(model, "R and C must be greater than zero (R = %g K/W, C = %g J/K).", p->R, p->C);
    }

    switch (p->init_mode) {
        case THERMAL_MASS_FIXED_START:
            return SIM_OK;                       /* T keeps its start value */
        case THERMAL_MASS_STEADY_STATE:
            x->T = p->T_amb + p->R * in->P;      /* dT/dt = 0 */
            return SIM_OK;
        default:
            return modelError(model, "init_mode %d is neither %d (fixed_start) nor %d (steady_state).",
                              p->init_mode, THERMAL_MASS_FIXED_START, THERMAL_MASS_STEADY_STATE);
    }
}
```

`modelError` takes a `printf`-like message; the FMU fails the initialization and logs it.
The initialize function is also the place to refuse parameter values your equations cannot run with. `min` and `max` in the variable table include their bounds, so `.min = SOME(0.0)` still allows 0; `thermal_mass` therefore refuses R = 0 and C = 0 here, before the first step would divide by them.

A state that the initialize function may replace is declared with `.initial = VAR_APPROX`:

```c
{ STATE(T), .start = 293.15, .unit = "K", .initial = VAR_APPROX, .description = "Temperature of the mass" },
```

Its start value is then published as a guess (`initial="approx"`): the integration tool can set it only before the initialization starts, and must not expect it to survive. The `thermal_mass` model (`src/models/thermal_mass/`) uses all three parts.

**When the initialize function runs.** In initialization mode the integration tool may set parameters and inputs and read outputs in turn, e.g. to find a consistent start of several connected FMUs. So that what it reads is what the simulation starts from, the FMU initializes your model for the current values whenever a variable is read after a set, and once more at the end of initialization mode if something was set since. Your initialize function may therefore run several times, and each run must give the start for the current values only:

- Every run starts from the same guesses: before each run, the FMU sets the states with `.initial = VAR_APPROX` back to the values they had when the initialization began. That is why `thermal_mass` in `fixed_start` mode can simply leave `T` alone, even after a run in `steady_state` mode.
- The internals keep what the previous run left in them. Use them to cache expensive work, such as a file that has already been read, but not to count runs or to accumulate.
- If your initialize function fails, the read fails too, with the same error that the end of initialization mode would report.

#### Discrete states and sampled-data update

A digital controller does not act continuously: it samples its inputs every `T_s` seconds, computes a new control signal and holds it until the next sample. csfmu models this with **discrete states**, values that change only at the **sample hits** `t_k = sampleOffset + k*sampleTime`, in a third function next to your two equations: the **discrete update**. The `sampled_pi_plant` model (`src/models/sampled_pi_plant/`) is the worked example: a first-order plant `tau*dx/dt = -x + k*u_c`, controlled by a PI controller that samples every 0.1 s. The `digital_balancer` model uses discrete states of all three types (a held force, a sample counter, a safety switch) to balance an inverted pendulum; its [example](../examples/digital_balancer/) shows the force as a staircase at three sample rates.

Declare the discrete states as a struct in `variables.h` (`double`, `int` or `bool` fields):

```c
/* discrete states: changed only by the discrete update at the sample hits */
typedef struct {
    double I;    /* sum of the sampled control errors times the sample time */
    double u_c;  /* control signal of the last sample, held until the next one */
    int    n;    /* number of samples taken */
} DiscreteStates;
```

publish them with `DISCRETE_STATE(field)` (or `DISCRETE_STATE_AS(field, "name")`) in the variable table, and write the update:

```c
/* variables.c */
{ DISCRETE_STATE(u_c), .start = 0.0, .unit = "1", .description = "Control signal of the last sample" },

/* equations.c */
simStatus sampledPiPlantUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    const Inputs*   in = model->inputs;
    const States*   x  = (const States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    double e = in->r - x->x;                 /* sample the plant */
    xd->u_c = p->Kp * e + p->Ki * xd->I;     /* new control signal, held until the next sample */
    xd->I += model->def->sampleTime * e;
    xd->n += 1;
    return SIM_OK;
}
```

The state and output equations read the discrete states (`model->discreteStates`) like any other value; only the update changes them. The model definition names the update and the grid of the sample hits:

```c
    .sizeOfDiscreteStates = sizeof(DiscreteStates),
    ...
    .discreteUpdate = sampledPiPlantUpdate,
    .sampleTime     = 0.1,   /* greater than 0 */
    .sampleOffset   = 0.0,   /* the hit with k = 0: at least 0 and less than sampleTime */
```

**When the update runs:**

- At every sample hit. The FMU ends an integration step exactly at each hit and starts the next one from there, so no integration step spans a hit, however the communication steps fall on the grid. The hits are computed from the integer `k`, so they do not drift over a long run, and they lie on the grid of `sampleOffset` whatever the start time of the simulation.
- Right before the update, the outputs and local variables are computed for the values before it, so the update may read them.
- A hit at a communication point is processed at the start of the step that begins there, after the integration tool has set the inputs. So the outputs read at that point show the values before the update (in `sampled_pi_plant`, `u` is the control signal of the previous sample), and the update sees the inputs set at that point. The hit at the start time is processed by the first step. A communication point counts as being at a hit if it differs from it by less than `1e-9*sampleTime` (or by rounding), as the clock of an integration tool that adds up its step sizes may.
- The update returns `SIM_OK`, `modelError(...)` if the model cannot continue, or `modelDiscard(...)` for a numerical failure, which discards the communication step like a Real discrete state that becomes NaN or infinite.

Discrete states are part of the FMU state, and a discarded step rolls back the updates it made. Like states, they can be set until the initialization is finished; a discrete state that your initialize function computes is declared with `.initial = VAR_APPROX` and is then a guess, set back before every initialization run as described above. FMI 2.0 has no field for the sample time, so suggest it to the integration tool as `.defaultExperiment.stepSize`.

#### Time events

Some models switch at times that are known in advance but do not follow a fixed grid: a schedule that turns a heater on at 6:00 and off at 22:00, a setpoint profile, a dose given at fixed times. csfmu models this with **time events**: the model tells the FMU when its next switch is due (`getNextTimeEvent`), and the FMU ends its integration exactly there and runs the model's **event update** (`eventUpdate`). The `step_schedule` model (`src/models/step_schedule/`) is the worked example: a first-order lag `tau*dx/dt = -x + u_s` driven by a pulse, `u_s = u_hi` from `t_on = 0.33 s` until `t_off = 1.71 s` and `u_lo` before and after.

Keep the position in the schedule in a discrete state, let the equations read the signal from it, and let the event update move it on:

```c
/* variables.h */
#define STEP_SCHEDULE_BEFORE 0  /* t < t_on: u_s = u_lo */
#define STEP_SCHEDULE_ON     1  /* t_on <= t < t_off: u_s = u_hi */
#define STEP_SCHEDULE_AFTER  2  /* t_off <= t: u_s = u_lo */

typedef struct {
    int phase;  /* position in the schedule */
} DiscreteStates;

/* equations.c */
double stepScheduleNextTimeEvent(modelInstance* model)
{
    const Params*         p  = model->params;
    const DiscreteStates* xd = model->discreteStates;

    switch (xd->phase) {
        case STEP_SCHEDULE_BEFORE: return p->t_on;
        case STEP_SCHEDULE_ON:     return p->t_off;
        default:                   return INFINITY;  /* no further switch */
    }
}

simStatus stepScheduleEventUpdate(modelInstance* model)
{
    DiscreteStates* xd = model->discreteStates;

    if (xd->phase < STEP_SCHEDULE_AFTER) {
        xd->phase += 1;
    }
    return SIM_OK;
}
```

The state equation uses `u_s = (phase == STEP_SCHEDULE_ON) ? u_hi : u_lo`. The model definition names both functions:

```c
    .getNextTimeEvent = stepScheduleNextTimeEvent,
    .eventUpdate      = stepScheduleEventUpdate,
```

**Why a discrete state, not the time:** the last stage of the integration step that ends at `t_on` is evaluated at `t_on` too, and must still see `u_lo`; the first stage of the next step, at the same time, must see `u_hi`. Only a value that changes between the two steps can tell them apart. For the same reason, don't compare `model->time` with the switching time in the event update: at a communication point it is that point, which may differ from the switching time by the rounding of the integration tool's clock. Move the schedule on instead.

**When the event update runs:**

- The FMU asks for the next time event at the start of every communication step and after every update, so `getNextTimeEvent` computes it from the model's values (parameters, discrete states, internals, time) and changes nothing. A tunable parameter that the integration tool changes takes effect at the next step. `INFINITY` means that no event is left.
- At every time event, the FMU ends an integration step exactly there and starts the next one from there, so no integration step spans a switch, wherever the communication points lie. Stepping through the switch instead would cost accuracy of the order of the step size; `step_schedule` meets its exact solution at the accuracy of `RUNGE_KUTTA_4` on smooth pieces.
- Right before the update, the outputs and local variables are computed for the values before it, so the update may read them. Besides the discrete states and the internals, the event update may change the states, e.g. a quantity that jumps at the event (a reset).
- A time event at a communication point is processed at the start of the step that begins there, as a sample hit is: the outputs read there show the values before the switch (in `step_schedule`, `u_s` still shows `u_lo` at `t = t_on`), and the update sees the inputs set at that point. A communication point counts as being at a time event if it differs from it by less than `1e-9*max(1, |t|)`, as the clock of an integration tool that adds up its step sizes may.
- A time that is not after the current one is processed at once, without integrating. If a step starts after a scheduled switch, the switch is caught up at the start of the step, and the FMU asks again until the model returns a later time. A model that keeps returning such a time more than 1000 times at one point in time stops the simulation with an error.
- If a time event and a sample hit fall on the same point in time, the outputs are computed once, then the event update runs, then the discrete update, so the sample sees the switched values.
- The update returns `SIM_OK`, `modelError(...)` if the model cannot continue, or `modelDiscard(...)` for a numerical failure, which discards the communication step like a state or a Real discrete state that becomes NaN or infinite.

**Starting later:** if the simulation may start after the first switch, set the position in the schedule from the start time in your initialize function, so that the values read in initialization mode are right. `step_schedule` declares `phase` with `.initial = VAR_APPROX` and sets it from `model->time`; a start exactly at `t_on` keeps `phase` before the switch, which the first step then processes.

#### State events

Other switches happen when the state reaches a condition, at a time nobody knows in advance: a ball hits the floor, a valve opens at a pressure, a friction force lets go. csfmu models this with **state events**: the model describes each condition by an **event indicator** `z(t, x, u)`, a continuous function whose sign tells the two sides apart (`getEventIndicators`). The FMU watches the indicators while it integrates, finds the time where one changes sides, and runs the model's event update (`eventUpdate`) there. The `bouncing_ball` model (`src/models/bouncing_ball/`) is the worked example: a ball dropped from 1 m, which bounces back with 0.7 times its speed until it rests. Its [example](../examples/bouncing_ball/) drops three balls with different restitution and counts their impacts as they pile up.

The indicator of the ball is its height, with the sign chosen so that the ball on the floor counts as above it (see below):

```c
/* equations.c */
void bouncingBallEventIndicators(modelInstance* model)
{
    const States* x = (const States*)model->states;

    model->eventIndicators[0] = -x->h;  /* z <= 0: on or above the floor, z > 0: below it */
}

simStatus bouncingBallEventUpdate(modelInstance* model)
{
    const Params*   p  = model->params;
    States*         x  = (States*)model->states;
    DiscreteStates* xd = model->discreteStates;

    if (xd->resting || !(x->h <= 0.0 && x->v < 0.0)) {
        return SIM_OK;  /* no impact due: change nothing */
    }

    double impact = -sqrt(fmax(0.0, x->v * x->v + 2.0 * p->g * x->h));  /* the speed at the floor */
    double rebound = -p->e * impact;
    x->h = 0.0;
    xd->bounces += 1;
    xd->t_impact = model->time;
    if (rebound < p->v_min) {
        x->v = 0.0;           /* too slow to bounce: the ball rests */
        xd->resting = true;
    } else {
        x->v = rebound;
    }
    return SIM_OK;
}
```

The update finds the ball a little below the floor (`h <= 0`, see below), so it takes the speed of impact from the energy, `v² + 2·g·h`: the speed the ball had at the floor. A ball put back on the floor then gains nothing from where it was found. The state equation stops the ball while `resting` is set (both derivatives 0). The model definition gives the number of indicators and names both functions:

```c
    .eventUpdate             = bouncingBallEventUpdate,
    .numberOfEventIndicators = 1,
    .getEventIndicators      = bouncingBallEventIndicators,
```

**How the FMU finds an event:**

- An event indicator lies in one of two domains, `z > 0` or `z <= 0`, as in FMI. After every integration step the FMU compares the domains with those of the last event. If one has changed, it takes the step again from its start, to trial times in between, until it knows the time of the change to within `max(1e-12, 1e-11*|t|)`. It uses your model's own integrator for this, so the state at the event is as accurate as anywhere else.
- The integration ends at the first trial time found on the new side, and the event update runs there: it already sees the indicator on its new side (`h <= 0` above). Then the integration starts again from there. With several indicators, the earliest change counts; indicators that change at the same instant run one event update.
- Right before the update, the outputs and local variables are computed for the values before it. After the update, the domains of the indicators are taken as they are, so an indicator that the update moves across its zero (the ball put back on the floor) does not trigger again.
- An event within `1e-9*max(1, |t|)` of the end of a communication step is processed at the start of the next one, like a time event there. The FMU keeps the domains of the last event in its state for this, and the same rule makes an event out of an input or a parameter that the integration tool changes so that an indicator jumps across its zero: it is processed at the start of the next step.
- The event update decides from the values of the model what is due; it is not told which indicator changed. It runs once for everything due at one instant (a time event and a state event at the same time run one update), and it may run when none of its conditions holds. Then it must change nothing, as `bouncingBallEventUpdate` does. A model with time events and event indicators therefore checks in its event update whether its time event is due, e.g. whether the time its `getNextTimeEvent` returns is at most `1e-9*max(1, |t|)` after `model->time`.
- The event update returns `SIM_OK`, `modelError(...)` if the model cannot continue, or `modelDiscard(...)` for a numerical failure, which discards the communication step like an indicator that becomes NaN or infinite.

**Choosing an indicator:**

- **Read only what the state equation reads**: the time, the states, the inputs, the parameters, the discrete states and the internals, never the outputs or the local variables. The FMU evaluates the indicators at the end of every integration step, at the trial times and at every event.
- **Choose the sign so that the state after the update lies in `z <= 0`** when it is on the switching surface. The ball put back on the floor has `h = 0`: with `z = -h` that is `z = 0`, the domain `z <= 0` of the ball above the floor, so the next impact is a change of domain again. With `z = h` the ball on the floor would count as below it, and the next impact would be no change at all.
- **A change of domain and back within one integration step is not seen.** `maxStepSize` bounds the steps. A good choice of sign avoids most of these cases: the bouncing ball finds its last impacts, a quarter of a millisecond apart, with steps of 10 ms, because every flight starts on the floor (`z = 0`) and ends below it (`z > 0`).
- **Scale the indicators to values of order one.**
- **End accumulating events in the model.** Without `v_min`, the impacts of the ball would come ever faster and accumulate at 2.5586 s (Zeno behavior). More than 1000 events in a row, each within `1e-9*max(1, |t|)` of the one before, stop the simulation with an error: a sign of an indicator that chatters or of events that accumulate.

The FMU finds and processes the events inside its communication steps; the integration tool sees their effect at the next communication point. `bouncing_ball` finds all 24 impacts within 2.7e-10 s of their exact times, whether the communication steps are 1 ms or one step of 3 s covers them all.

**Events at the end of the step.** Locating an event costs further steps, and how many depends on the indicator (see Real time in [Choosing the integrator](#choosing-the-integrator)). A model for a fixed frame can instead have its events processed at the end of the integration step in which an indicator changed its domain, without locating them:

```c
    .eventLocation = EVENT_AT_STEP_END,
```

Every step then costs the same, with an event or without. The bouncing ball in frames of 1 ms with `RUNGE_KUTTA_4` takes one step of 4 evaluations of the state equation in every frame, where locating an impact costs 7 to 16 steps in its frame (its C test, `tests/models/bouncing_ball/test_bouncing_ball_frames.c`, runs a copy of the model both ways). The price is the time of the events: an event comes up to one step late, and the event update sees the state where the step ended, past the switching surface. Write the update for that, as the ball does with its speed at the floor: it comes to rest after the 24 impacts of the exact solution, each at most one frame after the ball crossed the floor, and leaves the floor with the exact speeds. The delays add up over the bounces, so it rests at 2.572 s instead of 2.558 s. Had it bounced back with the speed it has where the step ended, it would have gained energy at every impact and never come to rest: it keeps bouncing at about 16 mm/s, every 4 ms.

With one integration step per communication step, every event falls on the end of a communication step, and it is processed at the start of the next one, like any event there: the outputs at the communication point still show the ball below the floor, and the update runs with the inputs the integration tool sets for the next step. `EVENT_AT_STEP_END` is for the fixed-step methods, whose steps are at most `maxStepSize`; the build checks it, because `DORMAND_PRINCE_5` and `ROS34PW2` may take a long step across an event. `EVENT_LOCATE`, the default, locates every event.

#### Algebraic equations

Some models are not only differential equations: part of their variables follow from equations without derivatives, such as the currents of a circuit, which add up to 0 at every node, or a force that keeps two bodies together. csfmu lets you write such a model as it is, a state equation next to **algebraic equations**:

```
dx/dt = f(t, x, w, u)
    0 = g(t, x, w, u)
```

The **algebraic variables** `w` are not integrated: given the time, the states and the inputs, the FMU solves `g = 0` for them by Newton's method, before every evaluation of the state equation, of the event indicators and of the output equation. Your equations simply read them as known values. Every integrator works on such a model, because it only ever sees `f`. The `rc_network_dae` model (`src/models/rc_network_dae/`) is the worked example: a capacitor charged through a network of three resistors, whose node voltage `v_n` is an algebraic variable. Its [example](../examples/rc_network_dae/) shows it.

```
u --R1--+--R2--+
        |      |
       R3      C  (v_C)
        |      |
```

Declare the algebraic variables in a struct `Algebraics` of doubles, like the states, and list each in the [variable table](#the-variable-table) with `ALGEBRAIC()`:

```c
/* variables.h */
typedef struct {
    double v_n;  /* voltage of the node */
} Algebraics;

/* variables.c */
    { ALGEBRAIC(v_n), .start = 0.0, .unit = "V",
      .description = "Voltage of the node, solved from the current balance at the node" },
```

Write a function that computes the **residuals** `g` into `model->algebraicResiduals`, one per algebraic variable. For the network, the currents into the node add up to 0:

```c
/* equations.c */
void rcNetworkDaeResidual(modelInstance* model)
{
    const Params*     p  = model->params;
    const Inputs*     in = model->inputs;
    const States*     x  = (const States*)model->states;
    const Algebraics* w  = (const Algebraics*)model->algebraics;

    model->algebraicResiduals[0] = (in->u - w->v_n) / p->R1 - (w->v_n - x->v_C) / p->R2 - w->v_n / p->R3;
}

void rcNetworkDaeSystem(modelInstance* model)
{
    const Params*     p  = model->params;
    const States*     x  = (const States*)model->states;
    const Algebraics* w  = (const Algebraics*)model->algebraics;  /* solved */
    States*           dx = (States*)model->stateDerivatives;

    dx->v_C = (w->v_n - x->v_C) / (p->R2 * p->C);
}
```

The model definition gives the number of algebraic variables and names the function:

```c
    .numberOfAlgebraics   = NUMBER_OF_DOUBLES(Algebraics),
    .getAlgebraicResidual = rcNetworkDaeResidual,
```

**What the model must provide:**

- **Every algebraic variable is determined by the equations.** Given `t`, `x` and `u`, the Jacobian `∂g/∂w` must be nonsingular (an equation system of *index 1*). For the network, `∂g/∂v_n = -(1/R1 + 1/R2 + 1/R3)` is never 0. A model of higher index, e.g. with an algebraic constraint on the states themselves, must be reduced to index 1 before you write it down: that is a step of the modelling, not of the FMU.
- **The residual reads only what the state equation reads**: the time, the states, the algebraic variables, the inputs, the parameters, the discrete states and the internals. It is called many times per step, also at values that Newton's method only tries, and must change nothing but the residuals. The residuals may have any unit.
- **An output that reads an algebraic variable declares the inputs that reach it through the equations.** `node_voltage = v_n` does not read `u` itself, but `v_n` depends on `u` through `g`, so it declares `.dependsOn = "u"` (see [Direct feedthrough](#direct-feedthrough)). The test suite checks the declaration against the FMU.
- **A Jacobian or time derivative of your own is the partial derivative at fixed `w`.** `f` depends on the states also through `w`: the [Jacobian](#jacobian-optional) is `∂f/∂x + ∂f/∂w * dw/dx` along `g = 0`. Yours gives `∂f/∂x`, and the FMU adds `∂f/∂w * dw/dx` itself. Without one, the finite differences give the whole Jacobian.

**How the FMU solves the equations:**

- Newton's method starts from the last solution, which is part of the FMU state, and takes at least one step in every call. `∂g/∂w` comes from finite differences of your residual, with increments scaled by the nominal of each algebraic variable (`.nominal`, 1 if unset). The iteration has converged when its last correction is below `1e-3` of the tolerances of the integrators (the relative tolerance of the experiment, and `0.01 * tolerance * nominal` absolute), at most after 50 iterations. Below a tolerance of `2.2e-12` the bound is `10 * DBL_EPSILON / tolerance` of them instead, so that it stays above the rounding of `w`.
- **Within a communication step** a solution first reuses the LU decomposition of `∂g/∂w` that the solution before it left: one evaluation of your residual per correction, instead of one more per algebraic variable for a new `∂g/∂w`. With θ, the ratio of a correction to the one before it, the iteration has converged when `θ/(1 - θ)` times the last correction (its estimate of the error left) is below the same bound, so it always takes two corrections. It keeps the LU for the next solution only while θ stays at most 0.1; where a correction is more than half the one before, it starts again from the last solution with a new `∂g/∂w` in every iteration. So a solution in a step costs two to three evaluations of your residual, whatever the number of algebraic variables. Outside a step (the initialization, the outputs read after a variable was set) every iteration takes a new `∂g/∂w`.
- Where a full Newton step overshoots, Newton's method is **damped**: the step is halved (down to 1/1024 of it) until the next correction is shorter than this one. A strongly nonlinear residual, like the exponential current of a diode, then converges from far away too: after a jump of the input, or from a rough guess. Close to the solution the full step is taken.
- If the equations cannot be solved there (a residual that is NaN or infinite, a singular `∂g/∂w`, no step that shortens the correction, no convergence), the communication step is discarded and the FMU rolls back, as for any numerical failure. The methods with step-size control (`DORMAND_PRINCE_5`, `ROS34PW2`) first try a shorter step when it happens at a stage of a step, as they do for a stage that gives NaN: an attempt that overshoots to where the equations have no solution only costs a shorter step.
- The start value of an algebraic variable is the **guess** from which the first solution starts. It is published with `initial="approx"` and can be set before the initialization starts. For an exponential, like the current of a diode, put it on the flat side: Newton's method approaches from below the forward voltage in a few damped steps (4 to 10 iterations from guesses between -1 and 0.6 V in `rc_network_dae` with `use_diode`, at 5 to 24 V), but walks down the steep side by about `V_T` per iteration (about 20 from 1 V, 40 from 1.5 V, and a guess of 2 V exceeds the 50 allowed). Every initialization starts from the same guesses: the calculated parameters, then your initialize function, then the solution of `g` for the states it leaves. An initialize function that needs the algebraic variables for its own work calls `evaluateAlgebraics(model)` (`include/evaluate.h`) itself.
- The derivatives (the [Jacobian](#jacobian-optional), the [time derivative](#time-derivative-optional), the [directional derivatives](#directional-derivative-of-the-outputs-optional) after the initialization and the derivatives of the outputs) solve the equations once, at the current values. At the points of their finite differences the algebraic variables move by their linear response, `-(∂g/∂w)⁻¹·Δg` for the change `Δg` of the residuals, with `∂g/∂w` from central differences of your residual. No Newton iteration runs there, so no derivative depends on how far a solution converged. In initialization mode, the directional derivatives repeat the whole initialization per input, parameter or start value, the solution of `g` included.
- Before the initialization the algebraic variables hold their guesses, like the states with `initial="approx"`. From initialization mode on, the outputs that read them follow every input that is set: `rc_network_dae` shows the node voltage of a new source voltage at once.

`rc_network_dae` matches the analytic solution of the network at the accuracy of `RUNGE_KUTTA_4`, also after the source voltage steps, and its current balance holds to within `1e-18` A at every communication point. With `use_diode` a diode replaces `R3`, `i3 = I_s*(exp(v_n/V_T) - 1)`, and holds the node near its forward voltage of about 0.5 V: the residual becomes nonlinear, and a step of the source from 1 to 5 V takes 5 or 6 iterations with the damping (undamped, Newton's method would take 32 with the capacitor discharged, 12 to 17 with it charged to 0.2 to 0.4 V). In a sweep of source steps between -50 and 50 V none took more than 12. The capacitor voltage still converges with the order of the integrator, 4.

#### Mass matrix

The equations of motion of a mechanism come out of Lagrange's equations in the form **M(q)·q'' = f(q, q', u)**: a mass matrix times the accelerations equals the forces. Solved for the accelerations by hand, they become long formulas already for two bodies. csfmu lets you write such a model as it is derived:

```
M(t, x) * dx/dt = f(t, x, u)
```

Your state equation computes the **right-hand side** `f` into `model->stateDerivatives`, a second function computes the **mass matrix** `M`, and the FMU solves for `dx/dt` before anything else sees it. Every integrator works on such a model. The `double_pendulum_on_cart` model (`src/models/double_pendulum_on_cart/`) is the worked example: a cart that carries two point masses on massless rods, with the positions `q = (x, theta1, theta2)`. Its [example](../examples/double_pendulum_on_cart/) shows it.

Order the states as the positions first and their velocities after them. The first-order system then has the mass matrix `blockdiag(I, M(q))`: a position changes with its velocity (a unit row of the mass matrix), and the velocities follow `M(q)·q'' = f`. The unit rows need not be written: `.massMatrixFirstState` names the first state after them, and the mass matrix function writes only the block `M(q)` from there on. That needs the zeros on both sides of the block: no row of `M(q)` has an entry in the columns of the positions, as in every mechanism written this way.

```c
/* variables.h */
typedef struct {
    double x;       /* cart position */
    double theta1;  /* angle of the first rod from the downward vertical */
    double theta2;  /* angle of the second rod from the downward vertical */
    double v;       /* cart velocity */
    double omega1;  /* angular velocity of the first rod */
    double omega2;  /* angular velocity of the second rod */
} States;
```

The state equation writes the right-hand side, the mass matrix function writes `M` into `model->massMatrix`, row by row: `model->massMatrix[i*nx + j]` is **M_ij**, where `nx` is the number of states. `double_pendulum_on_cart` sets `.massMatrixFirstState = 3`, so it writes only the entries with `i, j ≥ 3`, the block of the velocities `v`, `omega1`, `omega2`, at the same indices. Every force goes into the right-hand side, also the friction in the pivots (`b1`, `b2`, 0 by default): the mass matrix only holds the inertia.

```c
/* equations.c */
void doublePendulumOnCartSystem(modelInstance* model)
{
    const Params* p  = model->params;
    const Inputs* in = model->inputs;
    const States* x  = (const States*)model->states;
    States*       f  = (States*)model->stateDerivatives;

    double s1 = sin(x->theta1);
    double s2 = sin(x->theta2);
    double s12 = sin(x->theta1 - x->theta2);
    double m12 = p->m1 + p->m2;

    f->x      = x->v;
    f->theta1 = x->omega1;
    f->theta2 = x->omega2;
    f->v      = in->F + m12 * p->l1 * s1 * x->omega1 * x->omega1 + p->m2 * p->l2 * s2 * x->omega2 * x->omega2;
    f->omega1 = -p->m2 * p->l1 * p->l2 * s12 * x->omega2 * x->omega2 - m12 * p->g * p->l1 * s1
              - p->b1 * x->omega1 + p->b2 * (x->omega2 - x->omega1);
    f->omega2 = p->m2 * p->l1 * p->l2 * s12 * x->omega1 * x->omega1 - p->m2 * p->g * p->l2 * s2
              - p->b2 * (x->omega2 - x->omega1);
}

void doublePendulumOnCartMassMatrix(modelInstance* model)
{
    enum { N = 6 };  /* number of states */
    const Params* p = model->params;
    const States* x = (const States*)model->states;
    double*       M = model->massMatrix;

    double c1 = cos(x->theta1);
    double c2 = cos(x->theta2);
    double c12 = cos(x->theta1 - x->theta2);
    double m12 = p->m1 + p->m2;

    /* velocities: M(q) * q'' = f */
    M[3 * N + 3] = p->M + m12;
    M[3 * N + 4] = m12 * p->l1 * c1;
    M[3 * N + 5] = p->m2 * p->l2 * c2;
    M[4 * N + 3] = M[3 * N + 4];
    M[4 * N + 4] = m12 * p->l1 * p->l1;
    M[4 * N + 5] = p->m2 * p->l1 * p->l2 * c12;
    M[5 * N + 3] = M[3 * N + 5];
    M[5 * N + 4] = M[4 * N + 5];
    M[5 * N + 5] = p->m2 * p->l2 * p->l2;
}
```

The model definition names the mass matrix function and the first state of its block:

```c
    .getStateDerivatives  = doublePendulumOnCartSystem,
    .getMassMatrix        = doublePendulumOnCartMassMatrix,
    .massMatrixFirstState = 3,  /* x, theta1, theta2 have unit rows: M writes the block from v on */
```

Without `.massMatrixFirstState` (0, the default), the mass matrix function writes all `nx·nx` entries, the unit rows and the zeros included.

**What the model must provide:**

- **`M` is nonsingular wherever the model runs.** The mass matrix of a mechanism is, as long as every mass and length is positive: its kinetic energy `½·q'ᵀ·M(q)·q'` is positive for every motion. The `min` bounds of the masses and lengths of `double_pendulum_on_cart` keep them positive.
- **Every entry of the block is written.** The FMU decomposes the block in place in `model->massMatrix`, so it holds no matrix from the call before: write every entry `M_ij` with `i, j ≥ massMatrixFirstState`, zeros included. The entries outside the block are not read.
- **The mass matrix reads only what the state equation reads**: the time, the states, the algebraic variables, the inputs, the parameters, the discrete states and the internals. It is called right after every evaluation of the state equation and at the perturbed points of the Jacobian and the time derivative, and must change nothing but the matrix.
- **A Jacobian or time derivative of your own is that of the right-hand side `f`** at fixed `M`. The FMU adds the part of `M⁻¹`, so the result is the derivative of the solved `dx/dt = M⁻¹·f`. Without one, the finite differences give the whole of it.

**How the FMU solves the equations:**

- After every evaluation of the state equation, the FMU decomposes `M` by LU with partial pivoting and solves `M·dx/dt = f`. The integrators, the [Jacobian](#jacobian-optional), the [time derivative](#time-derivative-optional) and the location of [state events](#state-events) all see the solved derivatives. That costs one decomposition of the block per evaluation, `(nx − k)³/3` operations with `k = massMatrixFirstState`, little for the few states of a mechanism; the states with unit rows cost nothing. With 45 states, of which 31 have unit rows, an evaluation of the derivatives took 1.0 µs with `k = 31` instead of 9.4 µs with the whole matrix. The Jacobian and the time derivative decompose `M` once, at the current states, and only evaluate it at their perturbed points: the change of `dx/dt` there is `M⁻¹·(Δf - ΔM·dx/dt)`, so a mass matrix that does not depend on a state adds exactly nothing to its column.
- If `M` is singular or not finite there, the communication step is discarded and the FMU rolls back, as for any numerical failure. The methods with step-size control (`DORMAND_PRINCE_5`, `ROS34PW2`) first try a shorter step when it happens at a stage of a step.
- Your mass matrix is only called at finite states. A trial step that overshoots can give a stage NaN states. There the derivatives are NaN without calling `M`, and the integrator handles them as it would without a mass matrix: the methods with step-size control try a shorter step.
- A model with [algebraic equations](#algebraic-equations) has them solved first, so its mass matrix may read the algebraic variables.

`double_pendulum_on_cart` keeps its energy and its horizontal momentum, computed from the positions and velocities of the two masses and not from `M(q)`, to within `3e-7` J and `5e-8` N·s over 10 s of chaotic motion at the step `1e-3`, and both drifts shrink with the order of the integrator, 4.

#### Resources

A model can carry data files, such as a table or a map. Put them into the folder `src/models/<model>/resources/`: the build packs it into the FMU as `resources/` and repackages the FMU whenever a file in it changes. When the FMU runs, the integration tool tells it where the unzipped `resources/` folder is, and your model finds it as `model->resourcePath`, an absolute path that ends with `/`.

Read your files in the initialize function (see [Initialization](#initialization)), into the [`Internals`](#internals). This is the `lookup_table_1d` model, which reads the file named by its [string parameter](#string-parameters) `table_file`:

```c
simStatus lookupTable1dInitialize(modelInstance* model)
{
    const Params* p = model->params;
    Internals* table = model->internals;

    /* the table of this file was read by an earlier run (see item 6 below) */
    if (table->numberOfPoints > 0 && strcmp(table->loadedFile, p->table_file) == 0) {
        return SIM_OK;
    }

    if (!model->resourcePath) {
        return modelError(model, "The FMU has no resource folder, so the table file '%s' cannot be read.",
                          p->table_file);
    }

    /* model->resourcePath ends with '/': append the file name */
    size_t size = strlen(model->resourcePath) + strlen(p->table_file) + 1;
    char* path = malloc(size);
    ...
    snprintf(path, size, "%s%s", model->resourcePath, p->table_file);

    FILE* file = modelOpenFile(path, "rb");
    if (!file) {
        return modelError(model, "Cannot open the table file '%s'.", path);
    }
    ...
}
```

Things to know:

1. **Open files with `modelOpenFile`.** It takes the same arguments as `fopen`, but the path is UTF-8 on every platform. On Windows `fopen` would fail as soon as the path contains a character such as `ä`, e.g. in the temporary folder of a user with such a name.
2. **Report problems with `modelError`.** A missing or invalid file fails the initialization, and the message, which should name the file by its full path, reaches the log of the integration tool.
3. **`model->resourcePath` can be NULL.** This happens if the integration tool does not give the folder as a `file:` URI. Check it before you use it, as above.
4. **Before initialization mode the data is not there yet.** Outputs that need it cannot be computed before; `lookup_table_1d` returns NaN for them until then. In initialization mode they are already computed, because a read initializes the model (see [Initialization](#initialization)).
5. **Allocate in the initialization, not in a step.** Memory for paths or buffers may be allocated in the initialize function (free it there too); the data itself belongs into the `Internals`, so that it is part of the FMU state.
6. **Read a file only once.** The initialize function may run several times in initialization mode (see [Initialization](#initialization)). `lookup_table_1d` keeps the name of the file its table came from (`loadedFile`) in its internals, next to the table, and reads the file again only for another `table_file`. `fmi2Reset` zeroes the internals, so a new simulation reads the file again.

#### C++ Models

You can also implement your equations in C++ by naming the file `equations.cpp`. This lets you use classes, the C++ standard library, templates, and other C++ features inside your model. `uv run csfmu new <model> --cpp` creates a model with its equations in C++.

The only requirement is that the two equation functions must have **C linkage** (via `extern "C"`). Everything else can be pure C++.

Here is the `pendulum_on_cart` model as an example:

```cpp
// equations.cpp
#include "variables.h"
#include <cmath>

class PendulumOnCart {
public:
    PendulumOnCart(const States& states, const Inputs& inputs, const Params& params)
        : x_dot(states.x_dot),
          theta(states.theta), theta_dot(states.theta_dot),
          F(inputs.F),
          M(params.M), m(params.m), l(params.l), g(params.g) {}

    void derivatives(States& dx) const {
        double sinTh = std::sin(theta);
        double cosTh = std::cos(theta);
        double denom = M + m * sinTh * sinTh;

        dx.x         = x_dot;
        dx.x_dot     = (F + m * sinTh * (l * theta_dot * theta_dot + g * cosTh)) / denom;
        dx.theta     = theta_dot;
        dx.theta_dot = (-F * cosTh - m * l * theta_dot * theta_dot * cosTh * sinTh
                        - (M + m) * g * sinTh) / (l * denom);
    }

private:
    double x_dot, theta, theta_dot;
    double F;
    double M, m, l, g;
};

extern "C" {

void pendulumOnCartSystem(modelInstance* model) {
    const States& states = *reinterpret_cast<const States*>(model->states);
    const Inputs& inputs = *static_cast<const Inputs*>(model->inputs);
    const Params& params = *static_cast<const Params*>(model->params);
    States&       dx     = *reinterpret_cast<States*>(model->stateDerivatives);

    PendulumOnCart p(states, inputs, params);
    p.derivatives(dx);
}

void pendulumOnCartOutputs(modelInstance* model) {
    const States& states  = *reinterpret_cast<const States*>(model->states);
    Outputs&      outputs = *static_cast<Outputs*>(model->outputs);

    outputs.x     = states.x;
    outputs.theta = states.theta;
}

}  // extern "C"
```

Key points for C++ models:
- Only the wrapper functions need `extern "C"` — internal classes and helpers do not
- The `model.h` and `integrator.h` headers already have `extern "C"` guards, so they can be `#include`d from `.cpp` files directly
- C++ does not convert `void*` implicitly, so the storage blocks need explicit casts
- `variables.c` stays a C file (see below), also for C++ models

---

### `variables.c`

This file is the **single source of truth** about your model. It contains two things: the table of published variables, and the model definition.

#### The variable table

Every variable you want to be visible from outside gets one entry. The entry starts with a macro that names the struct field:

| Macro | Declares a field of | Role |
|-------|---------------------|------|
| `PARAM(field)` | `Params` | parameter |
| `CALCULATED_PARAM(field)` | `Params` | calculated parameter (see [Initialization](#initialization)) |
| `INPUT(field)` | `Inputs` | input |
| `OUTPUT(field)` | `Outputs` | output |
| `LOCAL(field)` | `Locals` | local variable |
| `STATE(field)` | `States` | continuous state |

The macro derives the **name**, the **type** and the **storage location** from the struct field itself, so these can never get out of sync with your structs. A field with an unsupported type does not compile.

After the macro you can add optional properties:

| Property | Meaning | Example |
|----------|---------|---------|
| `.start` | Start value (default 0): a finite number, for `int` a whole number in the range of `int`. For `bool` use 0 or 1 | `.start = 10.0` |
| `.startString` | String parameters only: the start text (default `""`) | `.startString = "table.csv"` |
| `.unit` | Unit name (real variables) | `.unit = "s"` |
| `.description` | Human readable description: one line of text, in UTF-8 | `.description = "Prandtl number"` |
| `.min`, `.max` | Bounds: finite numbers, for `int` whole numbers in the range of `int` | `.min = SOME(0.0)` |
| `.nominal` | Nominal value: the typical magnitude (real variables), greater than 0; 0 (default) means 1. For a state it scales the finite differences of the [Jacobian](#jacobian-optional) and the absolute tolerance of the integrators (see [Choosing the integrator](#choosing-the-integrator)). For an input, a parameter or a state it scales the increment of the [directional derivatives](csfmu_fmi2Reference.md#fmi2getdirectionalderivative) | `.nominal = 1.0` |
| `.variability` | Parameters and calculated parameters only: `VAR_TUNABLE` (default) or `VAR_FIXED` | `.variability = VAR_FIXED` |
| `.initial` | States only: `VAR_EXACT` (default) or `VAR_APPROX` if the initialize function may replace the start value (see [Initialization](#initialization)) | `.initial = VAR_APPROX` |
| `.dependsOn` | Outputs only: the inputs the output depends on directly (see [below](#direct-feedthrough)) | `.dependsOn = ""` |
| `.declaredType` | `int` variables only: the enumeration type of the variable (see [Enumerations](#enumerations)) | `.declaredType = &INIT_MODE` |

```c
#include "variables.h"
#include "integrator.h"

/* published variables (order is free) */
static const modelVariable VARIABLES[] = {
    { PARAM(sigma), .start = 10.0,      .min = SOME(0.0), .description = "Prandtl number" },
    { PARAM(rho),   .start = 28.0,      .min = SOME(0.0), .description = "Rayleigh number" },
    { PARAM(beta),  .start = 8.0 / 3.0, .min = SOME(0.0), .description = "Geometric factor" },
    { OUTPUT(x), .dependsOn = "" },
    { OUTPUT(y), .dependsOn = "" },
    { OUTPUT(z), .dependsOn = "" },
    { STATE_AS(x, "state_x"), .start = 1.0 },
    { STATE_AS(y, "state_y"), .start = 1.0 },
    { STATE_AS(z, "state_z"), .start = 1.0 },
};
```

Things to know:

1. **The order of the entries is free.** Group them however you find readable.
2. **Names must be unique.** By default a variable is published under its field name. Here `Outputs` and `States` both have a field `x`, so the states are published under a different name with `STATE_AS(field, "name")`. The same exists as `PARAM_AS`, `CALCULATED_PARAM_AS`, `INPUT_AS`, `OUTPUT_AS` and `LOCAL_AS`.
3. **Every state must be listed.** All fields of `States` have to appear in the table. The start value of a state is its initial condition.
4. **List every parameter, input, output and local variable too.** Only listed variables appear in the `modelDescription.xml`. The build does not stop you from leaving out a field of `Params`, `Inputs`, `Outputs` or `Locals`, but such a field cannot be reached from outside: an input that is never set, an output nobody can read, a parameter without a start value. Memory that your model needs but does not publish belongs into [`Internals`](#internals).
5. **Outputs declare the inputs they use.** `.dependsOn = ""` says that an output uses no input directly (the Lorenz attractor has none); see [Direct feedthrough](#direct-feedthrough).

If you break rule 2 or 3, the build stops with a message that tells you what to fix. So it does for a property outside what the table above allows, e.g. an infinite bound, `.start = 2.5` for an `int` or a line break in a description.

#### The model definition

The second part of the file ties everything together in one constant, which must be named `MODEL_DEFINITION`:

```c
const modelDefinition MODEL_DEFINITION = {
    /* model identifier */
    .name        = "lorenz_attractor",
    .guid        = "{8f2b38bf-0364-4276-913c-e8454dabf021}",
    .description = "Lorenz attractor",
    .version     = "1.0.0",

    /* variables */
    .variables         = VARIABLES,
    .numberOfVariables = ARRAY_LEN(VARIABLES),

    /* system dimensions */
    .sizeOfParams   = sizeof(Params),
    .sizeOfOutputs  = sizeof(Outputs),
    .numberOfStates = NUMBER_OF_DOUBLES(States),

    /* model equations */
    .getStateDerivatives = lorenzAttractor,
    .getOutputs          = lorenzAttractorOutputs,

    /* method for numerical integration */
    .integrator  = &DORMAND_PRINCE_5,
    .maxStepSize = 0.1,

    /* suggested simulation settings */
    .defaultExperiment = { .startTime = 0.0, .stopTime = 30.0, .tolerance = 1e-6, .stepSize = 0.01 },
};
```

| Field | Description |
|-------|-------------|
| `name` | Name of the model. Must match the folder name (it becomes the name of the FMU binary) |
| `guid` | Globally unique identifier for this FMU (use a UUID generator). Change it when the interface of your model changes |
| `description`, `version` | Optional meta data |
| `variables`, `numberOfVariables` | The variable table |
| `units`, `numberOfUnits` | Optional table that defines your units in SI base units (see below) |
| `sizeOfParams`, `sizeOfInputs`, `sizeOfOutputs`, `sizeOfLocals`, `sizeOfInternals`, `sizeOfDiscreteStates` | `sizeof` of the respective struct. Leave out what your model does not have |
| `numberOfStates` | Number of states, `NUMBER_OF_DOUBLES(States)` |
| `numberOfAlgebraics`, `getAlgebraicResidual` | Optional: the number of algebraic variables, `NUMBER_OF_DOUBLES(Algebraics)`, and the function that computes the residuals of the algebraic equations (see [Algebraic equations](#algebraic-equations)). A model with algebraic equations sets both |
| `getStateDerivatives`, `getOutputs` | Your two equations |
| `getJacobian` | Optional: the Jacobian of the state equation (see [Jacobian](#jacobian-optional)). Without it, it is computed by finite differences |
| `getTimeDerivative` | Optional: the time derivative of the state equation (see [Time derivative](#time-derivative-optional)). Without it, it is computed by a finite difference in time. `zeroTimeDerivative` if your equations do not depend on the time |
| `getMassMatrix` | Optional: the function that computes the mass matrix `M` of `M*dx/dt = f` (see [Mass matrix](#mass-matrix)). The state equation then computes the right-hand side `f`, and the FMU solves for `dx/dt` |
| `massMatrixFirstState` | Optional, with `getMassMatrix`: the first state after the states with unit rows, which come first, for a mass matrix `blockdiag(I, B)`. The mass matrix function then writes only the block `B` from this state on (see [Mass matrix](#mass-matrix)). 0, the default: the whole matrix |
| `getOutputDirectionalDerivative` | Optional: the derivatives of the outputs with respect to the inputs along a direction (see [Directional derivative of the outputs](#directional-derivative-of-the-outputs-optional)). Without it, they are computed by finite differences of the output equation |
| `integrator` | Numerical integration method: `&FORWARD_EULER` or `&RUNGE_KUTTA_4` with a fixed step, `&DORMAND_PRINCE_5`, which chooses its step size from the tolerance, and for stiff models `&ROS34PW2` (step size from the tolerance), or `&ROS34PW2_FIXED`, `&LINEARLY_IMPLICIT_EULER` or `&BACKWARD_EULER` (fixed step); see `include/integrator.h` and [Choosing the integrator](#choosing-the-integrator). Or one of your own (see [How to add your own Integrator](#how-to-add-your-own-integrator)) |
| `maxStepSize` | Maximum internal step size: the step of a fixed-step method, the upper bound of the steps of `DORMAND_PRINCE_5` and `ROS34PW2` |
| `calculateParameters`, `initialize` | Optional: computes the calculated parameters, and prepares the simulation (see [Initialization](#initialization)). `calculateParameters` is required if the model has calculated parameters |
| `discreteUpdate`, `sampleTime`, `sampleOffset` | Optional: updates the discrete states at the sample hits `sampleOffset + k*sampleTime` (see [Discrete states](#discrete-states-and-sampled-data-update)). A model with an update sets a `sampleTime` greater than 0 and a `sampleOffset` from 0 up to (not including) `sampleTime`; a model without one sets neither |
| `getNextTimeEvent`, `eventUpdate` | Optional: the time of the next time event, and the update at the time events and state events (see [Time events](#time-events)). A model with time events sets both |
| `numberOfEventIndicators`, `getEventIndicators` | Optional: the number of event indicators and the function that computes them (see [State events](#state-events)). A model with state events sets both and `eventUpdate` |
| `eventLocation` | Optional, with event indicators and a fixed-step method: `EVENT_AT_STEP_END` processes a state event at the end of the integration step in which it happened, so a step costs the same with an event as without one (see Events at the end of the step in [State events](#state-events)). `EVENT_LOCATE`, the default: every state event is located |
| `defaultExperiment` | Optional suggested simulation settings. Only the settings you give are published: the time window if `.stopTime` is greater than `.startTime`, `.tolerance` and `.stepSize` if they are greater than 0. Its `.tolerance` is also the relative tolerance the FMU uses when the integration tool defines none or an invalid one (`1e-6` if not set) |

**Step size of the integrator**: The FMU divides every communication step into steps of the integrator of at most `maxStepSize`. With a fixed-step method (`FORWARD_EULER`, `RUNGE_KUTTA_4`) it is the step itself: choose it small enough for the accuracy and stability you need. The Lorenz attractor uses `DORMAND_PRINCE_5`, which chooses its steps from the tolerance; there `maxStepSize = 0.1` only caps them (they stay below 0.05 at the tolerance 1e-6). See [Choosing the integrator](#choosing-the-integrator).

#### Choosing the integrator

- `FORWARD_EULER` and `RUNGE_KUTTA_4` take steps of a fixed size: every communication step is divided into equal steps of at most `maxStepSize`. You choose `maxStepSize` for the accuracy and stability you need: a mode of your model that decays with the time constant `τ` (an eigenvalue `-1/τ` of the Jacobian) is stable for steps below `2τ` with `FORWARD_EULER` and below `2.785τ` with `RUNGE_KUTTA_4`. The fastest such mode sets the limit, also where the solution itself changes slowly. The tolerance of the experiment has no effect.
- `DORMAND_PRINCE_5` chooses its step size itself: in every step it estimates the error and takes the longest step that meets the relative tolerance of the experiment (`model->relTol`, from `fmi2SetupExperiment` or `defaultExperiment.tolerance`) and an absolute tolerance of `0.01 * tolerance * nominal` per state. A step that is too inaccurate is repeated with a shorter one. Its steps are short where the solution changes fast and long where it is smooth, so it suits models whose time scales change during a run, and it reaches a given accuracy with fewer evaluations of the state equation. Set `.nominal` on states whose typical magnitude is far from 1. `maxStepSize` only caps its steps: set it large enough not to slow the method down, and small enough not to step over something your model does (e.g. a short pulse in time). The steps also end at every communication point.

These three suit **non-stiff** models. A model is **stiff** when its fastest dynamics are much faster than the solution it follows, e.g. a fast reaction that settles at once into a slowly drifting balance. An explicit method is then stable only for steps of the order of the fastest time scale, however smooth the solution is: `DORMAND_PRINCE_5` crawls along in short steps, and a fixed-step method needs a tiny `maxStepSize`. With a longer step it usually blows up until a state is no longer finite, and the FMU discards the step. On a nonlinear model the instability can also end in a wrong solution that stays finite, and nothing reports it: a car braked on a tire whose force follows the slip at once, simulated with `RUNGE_KUTTA_4` in steps of 1 ms, still creeps along at a few cm/s with its wheel turning back and forth, long after the exact solution has come to rest (measured in a Python model of a quarter car). So check `maxStepSize` against the fastest time scale of your model, or use an implicit method. For stiff models there are four implicit methods, which are stable at any step. They use the [Jacobian](#jacobian-optional) of your state equation (provide it, or it is computed by finite differences):

- `ROS34PW2` chooses its step size from the tolerance, like `DORMAND_PRINCE_5`, with the same relative and absolute tolerances. It is a linearly implicit (Rosenbrock) method of order 3: a step evaluates the Jacobian and the [time derivative](#time-derivative-optional) once, solves four linear systems with one matrix, and evaluates the state equation three more times; there is no iteration that could fail to converge. The fast components die out within one step (it is L-stable), so the steps follow the slow solution. Set `maxStepSize` large enough not to slow it down. This is the method for stiff models.
- `BACKWARD_EULER` takes steps of a fixed size, like `RUNGE_KUTTA_4`, and solves each step with Newton's method, evaluating the Jacobian in every iteration; the tolerance of the experiment decides when Newton's method has converged. It is of order 1, so it is robust rather than accurate. If Newton's method does not converge within 10 iterations (a step that is too long for a strongly nonlinear model), the FMU discards the communication step, and a shorter one may succeed.
- `ROS34PW2_FIXED` and `LINEARLY_IMPLICIT_EULER` take steps of a fixed size, like `RUNGE_KUTTA_4`, and are linearly implicit, like `ROS34PW2`: a step solves linear systems with one matrix, without iteration, and is never repeated, so every step costs the same. `ROS34PW2_FIXED` is the method of `ROS34PW2` (order 3) without the step-size control. `LINEARLY_IMPLICIT_EULER` is of order 1 and has the cheapest step of the stiff methods: one linear system. The tolerance has no effect on either. A step fails only if the derivatives, the Jacobian or the time derivative at its start are not finite, or if the matrix of its linear systems is singular.

A step of an implicit method costs more than an explicit one: it solves linear systems of the size of the state vector. It pays off when an explicit method would need far more steps for stability than for accuracy. Besides the state equation at the start of a step, the methods cost:

| Method | Step | Order | Stiff models | Cost of a step |
|---|---|---|---|---|
| `FORWARD_EULER` | fixed | 1 | no | fixed: nothing more |
| `RUNGE_KUTTA_4` | fixed | 4 | no | fixed: 3 evaluations of the state equation |
| `DORMAND_PRINCE_5` | from the tolerance | 5 | no | depends on the solution: 6 evaluations per attempt |
| `ROS34PW2` | from the tolerance | 3 | yes | depends on the solution: the Jacobian and the time derivative, and per attempt one LU decomposition and 3 evaluations |
| `BACKWARD_EULER` | fixed | 1 | yes | depends on the solution: per Newton iteration (at most 10) an evaluation, the Jacobian and one LU decomposition |
| `ROS34PW2_FIXED` | fixed | 3 | yes | fixed: the Jacobian, the time derivative, one LU decomposition and 3 evaluations |
| `LINEARLY_IMPLICIT_EULER` | fixed | 1 | yes | fixed: the Jacobian, the time derivative and one LU decomposition |

The Jacobian costs one evaluation of the state equation per state unless you provide it, the time derivative one evaluation unless you provide it (or bind `zeroTimeDerivative`). The FMU counts this work in every step and reports it in the log category `logStatistics` (see [statistics](csfmu_statistics.md)).

**Real time.** On a real-time target, such as a hardware-in-the-loop test bench, every communication step must finish within its frame, so the cost of a step must not depend on the solution. Choose a method whose cost is fixed: `FORWARD_EULER` or `RUNGE_KUTTA_4`, and for a stiff model `LINEARLY_IMPLICIT_EULER` or `ROS34PW2_FIXED`. With `maxStepSize` equal to the frame, every communication step is one step of the integrator. The `tire` model (`src/models/tire/`) runs this way: `LINEARLY_IMPLICIT_EULER` in steps of 1 ms, each costing one evaluation of its state equation, because it provides its Jacobian and binds `zeroTimeDerivative`; its [example](../examples/tire/) closes a car around it in Python, as a test bench does.

Events add to the cost of a frame. A [time event](#time-events) or a sample hit inside a frame splits its step in two. A [state event](#state-events) repeats the step at trial times until it is located, then takes one more step to the end of the frame: an impact of `bouncing_ball` in frames of 1 ms costs 7 to 16 steps instead of 1, and an indicator that is hard to locate up to about `4·log2(h/tolerance)` steps (about 120 for a frame of 1 ms), with the tolerance `max(1e-12, 1e-11*|t|)` of the location. Every event in the frame costs that again; the log category `logStatistics` shows the cost of every frame and, at the end, the largest one (see [statistics](csfmu_statistics.md)). A model for a fixed frame therefore has its state events processed at the end of the step (`.eventLocation = EVENT_AT_STEP_END`, see [State events](#state-events)): a frame with an event then costs one step, plus the event update, and the event comes up to one frame late. Or it smooths its switches where it can: `tire` turns its brake torque against the spin through `tanh(omega/omega_eps)`, rather than switching it at an event when the wheel stops.

`arenstorf_orbit` is the worked example of `DORMAND_PRINCE_5`: a satellite orbit whose steps differ by orders of magnitude between the passes close to the moon and the slow arcs far out. `van_der_pol` (with `mu = 1000`) and `robertson` are worked examples of `ROS34PW2` on stiff models, and `prothero_robinson` provides its own time derivative. `second_order_reaction` is the worked example of `BACKWARD_EULER`, and `tire` that of `LINEARLY_IMPLICIT_EULER` (see Real time above).

#### Units (optional)

If your variables have units, you can define them in terms of the SI base units (`kg`, `m`, `s`, `A`, `K`, `mol`, `cd`, `rad`). Give the exponent of each base unit; leave out the ones that are zero.

```c
static const modelUnit UNITS[] = {
    { .name = "kg",  .kg = 1 },
    { .name = "N",   .kg = 1, .m = 1, .s = -2 },
    { .name = "N/m", .kg = 1, .s = -2 },
};
```

and reference the table in the model definition with `.units = UNITS, .numberOfUnits = ARRAY_LEN(UNITS)`. See `src/models/mass_spring_damper/variables.c` for a complete example.

#### Integer and Boolean variables

A variable is an integer or a boolean simply because its struct field is an `int` or a `bool`:

```c
typedef struct {
    bool enable;  /* ramp runs while true */
    int  boost;   /* multiplier of the ramp rate */
} Inputs;

static const modelVariable VARIABLES[] = {
    { INPUT(enable), .start = 1 },
    { INPUT(boost),  .start = 1, .min = SOME(0) },
    ...
};
```

See `src/models/typed_demo` for a model that uses all three types in all roles.

#### Enumerations

An `int` variable whose values stand for named choices, such as a mode, can be published as an **enumeration**. The integration tool then shows the names instead of the numbers, and only the listed values can be set. Declare the items and the type in `variables.c`, and point the variable at its type with `.declaredType`. This is the `init_mode` parameter of the `thermal_mass` model:

```c
/* variables.h: the values of the items */
#define THERMAL_MASS_FIXED_START  1
#define THERMAL_MASS_STEADY_STATE 2

typedef struct {
    ...
    int init_mode;
} Params;

/* variables.c */
static const modelEnumerationItem INIT_MODE_ITEMS[] = {
    { .name = "fixed_start",  .value = THERMAL_MASS_FIXED_START,  .description = "T starts at its start value" },
    { .name = "steady_state", .value = THERMAL_MASS_STEADY_STATE, .description = "T starts in equilibrium" },
};

static const modelEnumeration INIT_MODE = {
    .name          = "InitMode",
    .description   = "Initialization of the temperature",
    .items         = INIT_MODE_ITEMS,
    .numberOfItems = ARRAY_LEN(INIT_MODE_ITEMS),
};

static const modelVariable VARIABLES[] = {
    { PARAM(init_mode), .declaredType = &INIT_MODE, .start = THERMAL_MASS_FIXED_START, .variability = VAR_FIXED },
    ...
};
```

Things to know:

1. **The field is an `int`.** It is set and read with `fmi2SetInteger` and `fmi2GetInteger`, like an Integer variable. Use `#define` constants (or the constants of a C `enum`) for the values, but not a C `enum` type for the field: its size and signedness depend on the compiler.
2. **The items are the only valid values.** Setting any other value, also one between two items, is an error. The start value must be one of the items, and the variable has no `.min` or `.max` of its own. The build checks this, and that the names and values of the items are unique.
3. **One type, many variables.** Several variables may point at the same type; it is published once in the `TypeDefinitions` of the `modelDescription.xml`.
4. **Computed values are your responsibility.** An output, local variable or calculated parameter can be an enumeration too; your equations must write the value of an item into it.

#### String parameters

A parameter can be a text, such as the name of a file. Declare it as a `char` array of the fixed size `MODEL_STRING_SIZE` and give its start value as `.startString`. This is the `table_file` parameter of the `lookup_table_1d` model:

```c
/* variables.h */
typedef struct {
    char table_file[MODEL_STRING_SIZE];
} Params;

/* variables.c */
static const modelVariable VARIABLES[] = {
    { PARAM(table_file), .startString = "table.csv", .variability = VAR_FIXED,
      .description = "Name of the table file with the columns u and y" },
    ...
};
```

Things to know:

1. **The size is always `MODEL_STRING_SIZE`.** A string holds at most `MODEL_STRING_SIZE - 1` (255) bytes of UTF-8 text plus the terminating `'\0'`. The limit counts bytes, not characters: `ä` takes two. The build stops if the field has another size or is a `char*` pointer, because a pointer has no room for the text.
2. **The FMU copies the text in.** `fmi2SetString` copies the text into the field, so the integration tool can free its own string after the call. A text that does not fit is refused with an error and the parameter keeps its value; it is never cut.
3. **Read it as a C string.** Your equations read `p->table_file` like any other `const char*`, but never write it.
4. **Fixed or tunable.** Like every parameter, a string is tunable unless you declare it `VAR_FIXED`. A string has no `.start`, `.unit`, `.min`, `.max` or `.nominal`, and the start text must not contain control characters such as a line break. The build checks all of this.
5. **Only parameters.** `PARAM` and `PARAM_AS` accept a string field; inputs, outputs, local variables, calculated parameters and states do not.

#### Why is this a C file?

The variable table uses two features of C that C++ does not offer in the same way (designated initializers in any order and `_Generic`). The file contains no logic, so there is nothing to gain from C++ here. A model with `equations.cpp` therefore still has a `variables.c`; see `src/models/pendulum_on_cart`.

---

### What happened to `modelDescription.xml`?

Every FMU contains a `modelDescription.xml`: the **FMU's public interface**. It tells integration tools everything they need to know about your model: its variables, capabilities, and metadata.

You do not write this file. During the build, a small program (`src/fmi2ModelDescription.c`) is linked with your model, reads its `MODEL_DEFINITION` and writes the file to `build/modelDescription.xml`, from where it is packaged into the FMU. This is how each role is translated:

| Role | causality | variability | initial |
|------|-----------|-------------|---------|
| parameter | `parameter` | `tunable` or `fixed` | `exact` |
| calculated parameter | `calculatedParameter` | `tunable` or `fixed` | `calculated` |
| input | `input` | `continuous` (real) or `discrete` (integer, enumeration, boolean) | |
| output | `output` | `continuous` (real) or `discrete` (integer, enumeration, boolean) | `calculated` |
| state | `local` | `continuous` | `exact` (`approx` with `.initial = VAR_APPROX`) |
| discrete state | `local` | `discrete` | `exact` (`approx` with `.initial = VAR_APPROX`) |
| local variable | `local` | `continuous` (real) or `discrete` (integer, boolean) | `calculated` |
| algebraic variable | `local` | `continuous` | `approx` |

A string parameter is published like any other parameter, with its start text: `<String start="table.csv"/>`.

The model name becomes the `modelIdentifier`, which is also the name of the binary inside the FMU. The `.name` of your model definition must therefore be equal to the name of your model folder; the build stops if it is not.

The **value reference** of a variable is simply its position in your variable table. The FMI implementation uses the same rule to find a variable, which is why the two can never disagree. When you use the FMU, always address variables **by name** and let your tool look up the value reference:

```python
result = simulate_fmu(
    "build/lorenz_attractor.fmu",
    start_values={"rho": 20.0, "state_x": 2.0},
    output=["x", "y", "z"],
)
```

Since the states are published, initial conditions can be set from outside like any other start value. Parameters marked `VAR_FIXED`, states and discrete states can be set until the initialization is finished; inputs and tunable parameters also between steps. A state or discrete state declared with `.initial = VAR_APPROX` can only be set before the initialization starts, and so can an [algebraic variable](#algebraic-equations), whose start value is always a guess (`initial="approx"`). Outputs, local variables and calculated parameters are computed by the model and can never be set. States, discrete states and local variables share the causality `local`; `initial` tells the local variables apart, and `variability` the states from the discrete states.

The `<ModelStructure>` at the end of the file has two lists. `<Outputs>` names every output with the inputs it depends on at the communication points, as you declare them with `.dependsOn` (see [Direct feedthrough](#direct-feedthrough)). `<InitialUnknowns>` names every output and every calculated parameter: the variables the initialization computes. They carry no dependencies, which means that they may depend on everything the initialization starts from, the inputs, the parameters and the start values with `initial="exact"`; which of these your initialize function uses is not part of the model definition. States, discrete states, local and algebraic variables are in neither list: FMI 2.0 lists states only together with a `<Derivatives>` list of their derivatives, which is optional for Co-Simulation and which csfmu leaves out (FMI 2.0.5, section 2.2.8). `tests/integration/test_model_structure.py` checks both lists for every model.

#### Direct feedthrough

An output has *direct feedthrough* if your output equation uses an input, e.g. `y = x + u`: the output then changes in the very moment the input is set. Integration tools need to know this to find algebraic loops when FMUs are connected in a feedback loop. In initialization mode they can solve such a loop by setting inputs and reading outputs in turn; during the simulation they read the outputs after `fmi2DoStep`, so the loop is broken at the communication points (FMI 2.0.5, section 4.2.4). Between steps csfmu also answers a read right after a set with the new inputs, which a standard integration tool does not rely on, but your own code may.

Only you know what your output equation does, so you declare it with `.dependsOn`, which takes the names of the inputs separated by spaces:

```c
    { OUTPUT(y), .dependsOn = "" },      /* y = x        : no input             */
    { OUTPUT(e), .dependsOn = "u" },     /* e = u - x    : only u               */
    { OUTPUT(z), .dependsOn = "u w" },   /* z = u + w    : u and w              */
    { OUTPUT(v) },                       /* not declared : assumed to be all    */
```

If you declare nothing, the `modelDescription.xml` says that the output depends on **all** inputs. That is always safe, but tools may then report algebraic loops that do not exist. Most models compute their outputs from the states only, so `.dependsOn = ""` is the common case. An output that reads an [algebraic variable](#algebraic-equations) declares the inputs that reach that variable through the algebraic equations, although the output equation does not read them itself.

The declaration also decides the partial derivatives the FMU reports to integration tools that solve such loops ([`fmi2GetDirectionalDerivative`](csfmu_fmi2Reference.md#fmi2getdirectionalderivative)). After the initialization an output gets exactly 0 from an input it does not declare, even if your output equation reads it, so an input that you leave out gives a wrong derivative as well as a wrong dependency. The derivatives with respect to the inputs it declares are computed by finite differences of your output equation, or by your own function (see [Directional derivative of the outputs](#directional-derivative-of-the-outputs-optional)).

The build checks that the names are inputs of your model, and the test suite (`tests/integration/test_feedthrough.py`) checks your declaration against the FMU in both directions:

- An output must **not** change when an input it does not depend on is set. This is checked between steps, where `.dependsOn` applies: in initialization mode an output may also follow an input through your initialize function (e.g. a steady state that depends on the input).
- An output **must** change right after an input it declares is set: in initialization mode, where an integration tool may set inputs and read outputs in turn, and between steps, where csfmu answers such a read too.

FMI itself only says that a declared output *may* depend on the input. The second check is stricter, so declare only real dependencies, and choose start values at which the dependency is active (e.g. a gain that is not 0, an input that is not in saturation). An undeclared output (all inputs) is not checked in this direction.

The `pi_controller` model (`src/models/pi_controller/`) is the worked example: `e = r - y_m` and `u = Kp*e + Ki*x_I` both declare `.dependsOn = "r y_m"`, and `tests/models/pi_controller/test_feedthrough_oracle.py` checks the values right after a set.

#### Quick Checklist

Before building your FMU, verify:

- [ ] `.name` matches your model folder name
- [ ] `.guid` is a new, unique identifier
- [ ] Every field of `States` is listed in the variable table
- [ ] A sampled-data model sets `.discreteUpdate`, `.sampleTime` and `.sampleOffset`, and `.sizeOfDiscreteStates`
- [ ] A model with time events sets `.getNextTimeEvent` and `.eventUpdate`
- [ ] A model with state events sets `.numberOfEventIndicators`, `.getEventIndicators` and `.eventUpdate`, and with `.eventLocation = EVENT_AT_STEP_END` a fixed-step method
- [ ] A model with algebraic equations lists every field of `Algebraics` with `ALGEBRAIC()` and sets `.numberOfAlgebraics` and `.getAlgebraicResidual`
- [ ] A model with a mass matrix sets `.getMassMatrix`, its state equation computes the right-hand side, and its mass matrix function writes every entry (of the block from `.massMatrixFirstState` on, if the model sets it)
- [ ] A model with its own directional derivative of the outputs sets `.getOutputDirectionalDerivative`, and the function writes every real output, 0 for an input the output does not declare in `.dependsOn`
- [ ] All `.start` values make sense for your model

---

## How to add your own Integrator

An integration method is described by an `integratorDef` (`include/model.h`): a name, a step function, the work memory it needs and its order, and for a method that chooses its step size, what it keeps from step to step. Most methods are **Runge-Kutta methods**, and for those you only write down their coefficients, the Butcher tableau: `FORWARD_EULER`, `RUNGE_KUTTA_4` and `DORMAND_PRINCE_5` in `src/integrator.c` are built that way. Any other method gets a step function of its own (see [Any other method](#any-other-method)).

### A Runge-Kutta method by its Butcher tableau

An s-stage Runge-Kutta method evaluates the state derivatives s times per step, each time at its own point:

```
k_i      = f(t + c_i*h, x + h * (a_i1*k_1 + ... + a_is*k_s))     i = 1 ... s
x(t + h) = x(t) + h * (b_1*k_1 + ... + b_s*k_s)
```

The coefficients are written as a table, the **Butcher tableau**. These are the explicit midpoint method (order 2) and the classic Runge-Kutta method (`RUNGE_KUTTA_4`):

```
  midpoint           Runge-Kutta 4

  0   |                0   |
  1/2 | 1/2            1/2 | 1/2
  ----+---------       1/2 | 0    1/2
      | 0    1         1   | 0    0    1
                       ----+-------------------
                           | 1/6  1/3  1/3  1/6
```

The left column holds the nodes `c`, the bottom row the weights `b`, and the block in between the coefficients `a`; empty cells are 0. `explicitRungeKuttaStep()` takes **explicit** methods: every stage only uses the stages before it, so the coefficients on and above the diagonal are 0, and the first stage is `f(t, x)`, so `c_1 = 0`. Textbooks list many such tableaus; you can copy them as they are. (Implicit tableaus have an engine of their own, see [below](#a-diagonally-implicit-runge-kutta-method).)

Here is the explicit midpoint method. Put it into your model's `variables.c`, above the `MODEL_DEFINITION` (it includes `integrator.h` already):

```c
/* the coefficients a, row by row: all s*s of them, zeros included */
static const double MIDPOINT_A[] = {
    0.0, 0.0,
    0.5, 0.0,
};
static const double MIDPOINT_B[] = { 0.0, 1.0 };  /* weights */
static const double MIDPOINT_C[] = { 0.0, 0.5 };  /* nodes */

static const butcherTableau MIDPOINT_TABLEAU = {
    .stages = 2,
    .a      = MIDPOINT_A,
    .b      = MIDPOINT_B,
    .c      = MIDPOINT_C,
};

/* one step with this tableau: explicitRungeKuttaStep() does the work */
static simStatus midpointStep(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;  /* a fixed-step method takes the whole step */
    return explicitRungeKuttaStep(model, &MIDPOINT_TABLEAU, hMax);
}

static const integratorDef MIDPOINT = {
    .name           = "explicit midpoint",
    .step           = midpointStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),  /* work memory for 2 stages */
    .order          = 2,
};
```

Then select it in the same file's model definition:

```c
    .integrator  = &MIDPOINT,
```

Things to know:

1. **The engine evaluates every stage at its own time** `t + c_i*h`, so a model that depends on time keeps the order of your method.
2. **The work memory follows from the number of stages.** `EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(s)` gives what `explicitRungeKuttaStep()` needs for s stages; pass the same s as in `.stages`.
3. **A tableau that does not fit is refused.** If it is not explicit, is incomplete or needs more work memory than the descriptor asks for, the first simulation step fails with an error that says why.
4. **Check the coefficients.** A wrong digit in a tableau still gives a method, only of a lower order. Compare the convergence of your model against a known solution, as `tests/models/forced_pt1/test_time.py` does for `RUNGE_KUTTA_4`.

### A Runge-Kutta method with step-size control

An **embedded** method has a second row of weights `b^` that gives a solution of lower order from the same stages. The difference of the two estimates the error of the step, and `embeddedRungeKuttaStep()` chooses the step size from it: it repeats a step that misses the tolerance with a shorter one and suggests the length of the next. Here is the smallest such method, Heun-Euler 2(1) (Heun's method, order 2, with explicit Euler as the embedded method, order 1):

```
  0 |
  1 | 1
  --+---------
    | 1/2  1/2      b
    | 1    0        b^
```

```c
static const double HEUN_EULER_A[]     = { 0.0, 0.0, 1.0, 0.0 };
static const double HEUN_EULER_B[]     = { 0.5, 0.5 };
static const double HEUN_EULER_B_HAT[] = { 1.0, 0.0 };  /* embedded weights */
static const double HEUN_EULER_C[]     = { 0.0, 1.0 };

static const butcherTableau HEUN_EULER_TABLEAU = {
    .stages        = 2,
    .a             = HEUN_EULER_A,
    .b             = HEUN_EULER_B,
    .c             = HEUN_EULER_C,
    .bHat          = HEUN_EULER_B_HAT,
    .embeddedOrder = 1,  /* order of the solution with b^ */
};

/* one step of at most hMax: the engine chooses its length */
static simStatus heunEulerStep(modelInstance* model, double hMax, double* hTaken)
{
    return embeddedRungeKuttaStep(model, &HEUN_EULER_TABLEAU, hMax, hTaken);
}

static const integratorDef HEUN_EULER = {
    .name           = "Heun-Euler 2(1)",
    .step           = heunEulerStep,
    .scratchVectors = EXPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),
    .order          = 2,
    .adaptive       = true,                               /* takes steps shorter than offered */
    .sizeOfState    = sizeof(embeddedRungeKuttaState),    /* keeps its step-size guess */
};
```

Things to know:

1. **`.adaptive = true`** tells the simulation that the method may take less than the step it is offered. It offers `min(maxStepSize, what remains to the communication point)` every time, and what remains also if it is at most `1e-9 * maxStepSize` longer than `maxStepSize`, so that rounding does not leave a step of about `1e-15` s.
2. **The step-size guess is part of the FMU state.** `.sizeOfState` reserves `model->integratorState`, which is zeroed when the model is reset and saved with the FMU state, so a restored state continues with exactly the same steps.
3. **First same as last.** If the last row of `a` equals `b` and the last node is 1, the last stage of a step is the derivative at its end, and the next step can start with it. Mark such a method with `.firstSameAsLast = true` to save one evaluation per step, as `DORMAND_PRINCE_5` does. The step refuses the mark on a tableau that is not, and the build refuses it on a method that is not adaptive.
4. **Failures.** A step whose error estimate is not finite (a stage that cannot be evaluated, e.g. a NaN), or one of whose stages `evaluateDerivatives()` discards (e.g. algebraic equations without a solution there), is repeated with a shorter step, like one that is too inaccurate. If the step would have to be shorter than the time can resolve, the FMU discards the communication step.

### A diagonally implicit Runge-Kutta method

A **diagonally implicit** tableau may also have coefficients on the diagonal: every stage depends on itself and the stages before it, `a_ij = 0` for `j > i`. Such a method is stable at any step on a stiff model. `diagonallyImplicitRungeKuttaStep()` solves every stage with Newton's method (with the Jacobian at every iteration, the model's or by finite differences); `BACKWARD_EULER` is built on it. Here is the 2-stage method of Alexander (order 2, L-stable), with `gamma = 1 - sqrt(2)/2`:

```
  gamma | gamma
  1     | 1-gamma  gamma
  ------+----------------
        | 1-gamma  gamma
```

```c
#define GAMMA 0.29289321881345247560

static const double SDIRK2_A[] = { GAMMA, 0.0, 1.0 - GAMMA, GAMMA };
static const double SDIRK2_B[] = { 1.0 - GAMMA, GAMMA };
static const double SDIRK2_C[] = { GAMMA, 1.0 };

static const butcherTableau SDIRK2_TABLEAU = {
    .stages = 2, .a = SDIRK2_A, .b = SDIRK2_B, .c = SDIRK2_C,
};

static simStatus sdirk2Step(modelInstance* model, double hMax, double* hTaken)
{
    *hTaken = hMax;
    return diagonallyImplicitRungeKuttaStep(model, &SDIRK2_TABLEAU, hMax);
}

static const integratorDef SDIRK2 = {
    .name           = "SDIRK2",
    .step           = sdirk2Step,
    .scratchVectors = DIAGONALLY_IMPLICIT_RUNGE_KUTTA_SCRATCH_VECTORS(2),
    .order          = 2,
    .needsJacobian  = true,  /* the instance gets the work memory of the Jacobian */
};
```

The method takes fixed steps, and a stage whose Newton's method does not converge discards the communication step. A **Rosenbrock method** of your own works the same way with its coefficients: a `rosenbrockMethod` (`alpha`, `gamma`, `b`, `b^`, as they are published) passed to `rosenbrockStep()`, which chooses the step size; its descriptor sets `.adaptive`, `.needsJacobian`, `.sizeOfState = sizeof(embeddedRungeKuttaState)` and `.scratchVectors = ROSENBROCK_SCRATCH_VECTORS(s)`, as `ROS34PW2` in `src/integrator.c` does. Passed to `rosenbrockFixedStep()` instead, it takes fixed steps and needs no embedded weights (`bHat` may be `NULL`); its descriptor then sets only `.needsJacobian` and `.scratchVectors`, as `ROS34PW2_FIXED` and `LINEARLY_IMPLICIT_EULER` do.

### Any other method

A method that is not a Runge-Kutta method gets a step function of its own, which takes one step from the current time:
```c
simStatus step(modelInstance* model, double hMax, double* hTaken);
```

The contract is (see `include/integrator.h`):
* On entry **model->time** is the time **t** at the start of the step, and **model->stateDerivatives** holds the derivatives at **t** and the current state: the simulation has evaluated them right before the call
* The function updates **model->states** in-place with the result of the step and writes the length of the step to **\*hTaken**. A fixed-step method takes the whole step: `*hTaken = hMax`
* If your method needs further derivative evaluations, set **model->states** and **model->time** to the values of that stage and call **evaluateDerivatives(model)** (`include/evaluate.h`), never the state equation directly. If it does not return `SIM_OK`, return that status at once; a method with `.adaptive = true` may instead take `SIM_DISCARD` as a failed attempt, restore the states, the derivatives and the time of the start and try a shorter step, as `embeddedRungeKuttaStep()` does. Return `SIM_ERROR` at once in any case. Setting the stage time matters: otherwise a model that depends on time loses the order of your method
* Count the work only your method knows in **model->statistics.total** (see [statistics](csfmu_statistics.md)): every rejected attempt (`rejectedSteps++`), every LU decomposition of its matrix (`decompositions++`) and every Newton iteration (`newtonIterations++`). The evaluations, the Jacobians and the steps taken are counted for you
* On return **model->time** must be **t + \*hTaken**. The simulation checks this after every step: an integrator that takes another step or leaves another time (beyond rounding) makes the step fail with an error. A method with `.adaptive = true` may take a part of the step: `0 < *hTaken <= hMax`
* Return `SIM_OK`. The content of **model->stateDerivatives** after the step does not matter: the derivatives are evaluated again at the start of the next step. A method with `.firstSameAsLast = true` instead leaves the derivatives at **t + \*hTaken** and the new states there, and the next step of the same communication step starts with them
* What your method keeps from step to step (e.g. a step-size guess) goes into **model->integratorState**: `.sizeOfState` bytes, zero after a reset and part of the FMU state
* For intermediate results use **model->scratch**. It holds as many vectors of length nx as your descriptor asks for (`scratchVectors`), allocated once per instance. Do not use variable-length arrays (`double k1[nx]`): MSVC does not support them
* If your method needs the Jacobian (e.g. an implicit method), set **`.needsJacobian = true`** in its descriptor, so that the instance gets the work memory for it, and call **evaluateJacobian(model)** (`include/evaluate.h`); pass a status other than `SIM_OK` on. It writes the model's [Jacobian](#jacobian-optional), or its finite differences, into **model->jacobian** (nx·nx, row by row), and leaves **model->stateDerivatives** at the derivatives of the current state. **evaluateTimeDerivative(model)** does the same for the [time derivative](#time-derivative-optional), into **model->timeDerivative**. A linear system of that size (e.g. with `I - h*gamma*J`) is solved with **luDecompose()** and **luSolve()** (`include/linalg.h`), in place in **model->iterationMatrix**, so that `model->jacobian` stays for the next attempt, with **model->pivots** for the row interchanges. `luDecompose()` returns `nx` on success; any other value means the matrix is singular or not finite, and the step fails with `modelDiscard()` (or, in a method that chooses its step size, is repeated with a shorter one)

`explicitRungeKuttaStep()` in `src/integrator.c` follows this contract and is the reference implementation. A method that every model should be able to use belongs there too, with an `extern` declaration in `include/integrator.h`.

To see how your integrator changes a trajectory, record the model with `csfmu simulate` before and after you switch it, and compare the two files (see [simulation](csfmu_simulation.md#comparing-two-builds)).
