# A limit cycle, and stiffness: `van_der_pol`

![The van der Pol oscillator over two periods: for mu = 1, runs from three starts end on the same closed loop in the phase plane; x1 over time turns from a smooth oscillation (mu = 1) into a relaxation oscillation (mu = 1000); for mu = 1000 the solution creeps along a cubic curve in the Liénard plane and jumps across at its folds, and the step an explicit method could take stays near 1e-3 s, while the mean step of ROS34PW2 in each communication step, read from the log of the FMU, is 1 s on the slow branches and drops that low only at the jumps](../../docs/figures/van_der_pol.gif)

The van der Pol oscillator has a damping that is negative for small amplitudes and positive for large ones: small oscillations grow, large ones shrink. So every solution, except the rest point at the origin, settles on the same closed loop in the phase plane, the **limit cycle**, the attractor of the oscillator. The damping parameter `mu` sets its shape:

- For `mu = 1` it is a smooth oscillation with a period of 6.66 s, the textbook picture.
- For `mu = 1000` it becomes a **relaxation oscillation**: slow phases of about 800 s, in which `x1` creeps from ±2 to ±1, alternate with jumps to ∓2 that take a fraction of a second. That makes the model **stiff**: its fastest dynamics are far faster than the solution it follows.

The movie shows both, each over two of its periods (13.3 s and 3229 s), in four views:

- **Top left: `mu = 1` in the phase plane `(x1, x2)`.** Runs from the model's start `(2, 0)`, from `(0.1, 0)` inside and from `(−3, 3)` outside the loop all end on the limit cycle (grey).
- **Top right: `x1` over time, in periods**, for both `mu`: the smooth oscillation turns into a relaxation oscillation.
- **Bottom left: `mu = 1000` in the Liénard plane.** With `y = x1 − x1³/3 − x2/mu` the slow phases follow the cubic curve `y = x1 − x1³/3` (dashed), and at its folds (`x1 = ±1`) the solution jumps horizontally to the other branch.
- **Bottom right: how long a step of an explicit method could be** for `mu = 1000` at each moment (orange), against the mean step the model's integrator took in each communication step of 1 s, which the FMU logs (green; dotted, its cap `maxStepSize = 1`).

## What it showcases

- **A stiff model with `ROS34PW2`.** The linearly implicit method is stable at any step, so its steps follow the accuracy the tolerance asks for, not the fastest time scale of the model (see [choosing the integrator](../../docs/csfmu_gettingStarted.md#choosing-the-integrator)).
- **The Jacobian of the model.** `ROS34PW2` uses `∂f/∂x` in every step; the model provides it (`.getJacobian`, see [Jacobian](../../docs/csfmu_gettingStarted.md#jacobian-optional)). The time derivative `∂f/∂t` comes from a finite difference in time; the equations do not depend on time, so it is exactly 0.
- **The cost of every step, from the log of the FMU.** In its log category `logStatistics` the FMU logs what every `fmi2DoStep` cost: the steps of its integrator, the evaluations of the state equation, the Jacobians and more (see [the cost of a step](../../docs/csfmu_statistics.md)). The script reads the log with fmpy's `logger`; the green curve and the steps so far come from there.
- **A fixed parameter and start values of states, set before the initialization.** `mu` is `fixed` with the start value 1; the script sets it to 1000 with fmpy's `start_values`, before the FMU is initialized, and moves the start of the states `x1`, `x2` the same way.

## The model

```
dx1/dt = x2
dx2/dt = mu*(1 - x1^2)*x2 - x1

J = [ 0                  1             ]
    [ -2*mu*x1*x2 - 1    mu*(1 - x1^2) ]
```

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `mu` | parameter (fixed) | 1 | strength of the nonlinear damping (the larger, the stiffer) |
| `y1`, `y2` | outputs | | equal to the states |
| `x1`, `x2` | states | 2, 0 | position and velocity |

It lives in [`src/models/van_der_pol/`](../../src/models/van_der_pol/). `variables.c` binds the Jacobian and selects the stiff integrator; `maxStepSize` only caps its steps:

```c
.getJacobian = vanDerPolJacobian,

.integrator  = &ROS34PW2,
.maxStepSize = 1.0,
```

## Run it

```bash
uv run csfmu build van_der_pol
uv run python examples/van_der_pol/example_van_der_pol.py
uv run python examples/van_der_pol/example_van_der_pol.py --save docs/figures/van_der_pol.gif
```

The script simulates `mu = 1` from three starts over two periods (communication step 0.02 s), and `mu = 1000` over 3300 s with a communication step of 1 s. For `mu = 1000` it switches the logging of the FMU on (fmpy's `debug_logging`, which switches every category on) and keeps the messages of `logStatistics`: one line per communication step with the counts by name (`steps=…`, `derivatives=…`), and at the end the total and the largest communication step. The green curve is 1 s over the `steps` of each line. Every frame of the movie shows both at the same fraction of their two periods. Along the trajectory it evaluates the Jacobian of the model and its spectral radius `ρ(J)`, the magnitude of its fastest eigenvalue. An explicit method is stable only for steps `h` with `h·ρ(J)` below a bound of its own, about 2.8 for `RUNGE_KUTTA_4`, so the orange curve is `2.8/ρ(J)`. It does the same for `mu = 1`, from a run over 40 s, which also gives the period and the amplitude.

## What to look for

- **One loop for every start (`mu = 1`).** The run from inside spirals outward and the one from outside falls inward, and both end on the loop the model's own start `(2, 0)` is already on. The script measures its period, 6.6633 s, and its amplitude, `max |x1| = 2.0086`, the reference values of SciPy's Radau at `rtol = 1e-9`. Only the rest point `(0, 0)` stays where it is: it is unstable, so any start next to it spirals out.
- **A closed loop, never a butterfly.** The oscillator has two states, and in the plane a bounded solution can only settle on a fixed point or a closed loop (the Poincaré–Bendixson theorem): it cannot be chaotic. Chaos needs at least three states, as in the [`lorenz_attractor`](../lorenz_attractor/), whose attractor is shaped like a butterfly.
- **Slow phases and jumps (`mu = 1000`).** In the Liénard form the equations read `dx1/dt = mu·(x1 − x1³/3 − y)` and `dy/dt = x1/mu`: `x1` is fast and pulled onto the cubic curve, `y` drifts slowly along it. Each slow phase takes `(1.5 − ln 2)·mu ≈ 807 s`, so the period is about `(3 − 2·ln 2)·mu = 1613.7 s`. The script measures 1614.00 between two upward zero crossings of `x1`; the reference is 1614.40 (SciPy's Radau at `rtol = 1e-9`). At an output of 1 s the jumps fall between two communication points: they last less than a tenth of a second.
- **Why an explicit method fails here.** On the slow branches the Jacobian has the eigenvalue `mu·(1 − x1²)`, about −3000 at `x1 = 2`. The script prints:

  | `mu` | Explicit stability limit | Explicit steps per period |
  |------|--------------------------|---------------------------|
  | 1 | at least 0.94 s | 5 |
  | 1000 | 9.3e-4 s to 1.5e-3 s (median) | 1.04 million |

  For `mu = 1` stability is no constraint (the model's tests run it with `ROS34PW2` as well); for `mu = 1000` an explicit method would need a million steps per period to stay stable, whatever its accuracy. With `RUNGE_KUTTA_4` and `maxStepSize = 0.01`, `x1` is not finite after 0.04 s, and the FMU discards the first communication step.
- **Where `ROS34PW2` spends its steps.** In one communication step over a period it takes 3936 steps (`tests/unit/test_simulation_stiff.c`). 1566 of them are at `maxStepSize = 1` and cover 97 % of the period: on the slow branches only the cap limits them. 1235 steps fall into the two jumps, which last 0.07 s together, with steps down to 8e-6 s, and the rest into their approach and exit. There the solution itself changes fast, so the accuracy asks for short steps; on the slow branches, where an explicit method would still need steps of 1e-3 s, the implicit method does not.
- **The cost of every communication step.** The script prints from the log: 3202 of the 3300 communication steps are a single step of `ROS34PW2` with 4 evaluations of the state equation. The others lie in the 24 communication steps up to each jump, where the green curve drops, down to the orange one at the jump itself: the largest, from 3228 to 3229 s, takes 1082 steps and 4337 evaluations, a mean step of 9.2e-4 s, as short as the steps an explicit method needs everywhere. Over the two periods `ROS34PW2` takes 7919 steps and 31785 evaluations, an explicit method at least 2.07 million steps; `RUNGE_KUTTA_4` evaluates the state equation 4 times per step as well, so that is 261 times the evaluations. Only the first communication step, with 47 steps, is expensive for another reason: the start `(2, 0)` lies just off the slow curve, and the solution reaches it in a fast transient.
- **The spikes of the orange curve.** Close to the folds `mu·(1 − x1²)` passes 0, so the model is briefly not stiff, and an explicit method could take steps of about 0.1 s for a moment, just before the jump.
