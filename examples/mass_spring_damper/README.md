# A second-order system as two states: `mass_spring_damper`

![A mass on a spring and a weak damper is pulled by a constant force and oscillates around its new rest position with decaying amplitude; below, its position is traced along the analytic step response](../../docs/figures/mass_spring_damper.gif)

A mass on a spring and a weak damper, at rest, is pulled by a constant force of 1 N. It swings far past the point where the spring holds the force and oscillates around it, with an amplitude that decays slowly. Below the animation, the position computed by the FMU is traced along the analytic step response. The animation covers 30 s and runs at twice the real speed.

## What it showcases

- **A second-order system written as two first-order states.** `m·x'' + d·x' + k·x = u` becomes `dx/dt = v`, `dv/dt = (−k·x − d·v + u)/m`: the form every higher-order system takes in csfmu (see [system class](../../docs/csfmu_supportedModels.md#system-class)).
- **Outputs and states with the same names.** The outputs `x` and `v` are the states, and both structs call their fields `x` and `v`. Published names must be unique, so the states are published as `state_x` and `state_v` with `STATE_AS` (see [the variable table](../../docs/csfmu_gettingStarted.md#the-variable-table)).
- **An input that drives the model**, the force `u`, set by the integration tool and held over each communication step.

## The model

```
m*x'' + d*x' + k*x = u
=> dx/dt = v
   dv/dt = (-k*x - d*v + u) / m
```

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `m` | parameter | 1.0 kg | mass |
| `k` | parameter | 1.0 N/m | spring stiffness |
| `d` | parameter | 1.0 N.s/m (the example sets 0.2) | damping |
| `u` | input | 0.0 N | force on the mass |
| `x`, `v` | outputs | | position and velocity |
| `state_x`, `state_v` | states | 0.0 | position and velocity |

It lives in [`src/models/mass_spring_damper/`](../../src/models/mass_spring_damper/). `variables.c` publishes the states under their own names and integrates with the classic Runge-Kutta method:

```c
{ STATE_AS(x, "state_x"), .start = 0.0, .unit = "m", ... },
{ STATE_AS(v, "state_v"), .start = 0.0, .unit = "m/s", ... },
...
.integrator  = &RUNGE_KUTTA_4,
.maxStepSize = 1e-3,
```

## Run it

```bash
uv run csfmu build mass_spring_damper
uv run python examples/mass_spring_damper/example_mass_spring_damper.py
uv run python examples/mass_spring_damper/example_mass_spring_damper.py --save docs/figures/mass_spring_damper.gif
```

The script sets a weaker damper than the model's default (`d = 0.2` instead of 1, as a start value for fmpy), the force as an input table (1 N from t = 0), simulates 30 s, and shows the animation in a window; with `--save` it writes the GIF instead.

## What to look for

- With `m = k = 1` and `d = 0.2` the damping ratio is `zeta = d / (2·sqrt(k·m)) = 0.1`: weakly damped. The mass overshoots its rest position `u/k = 1 m` by 72.9 % at t = 3.16 s, exactly `e^(−π·zeta/sqrt(1 − zeta²))` at `π/omega_d`. One oscillation takes `2π/omega_d = 6.3 s`.
- The extremes come at `t_n = n·π/omega_d`, each `(u/k)·e^(−zeta·omega_n·t_n)` away from the rest position: the amplitude shrinks by a factor `e^(−zeta·omega_n·2π/omega_d) = 0.53` per oscillation. The script checks the last one in the 30 s: extreme 9 at t = 28.42 s, 0.0583 m from rest, as the theory says.
- The script compares the FMU with the analytic step response and prints the largest deviation: `3.5e-14`. Runge-Kutta 4 with steps of 1 ms is exact to rounding for this linear system.
