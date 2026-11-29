# Step-size control: `arenstorf_orbit`

![A satellite orbits earth and moon, in coordinates rotating with them and seen from outside; at tolerance 1e-9 it stays on the orbit, at 1e-6 it leaves it in the third period](../../docs/figures/arenstorf_orbit.gif)

A satellite flies between earth and moon on the Arenstorf orbit, a closed orbit of the restricted three-body problem and a classic test of step-size control (Hairer, Nørsett & Wanner, *Solving Ordinary Differential Equations I*). It starts, and returns every period, close to the moon, where it is fast; far out it is slow. The movie shows two satellites from the same start over three periods: one simulated with tolerance 1e-9 (blue), one with 1e-6 (orange, drawn wider underneath).

- **Left: rotating with earth and moon**, the coordinates of the model. Earth and moon stay in place, and the orbit is a closed curve.
- **Right: seen from outside.** The moon circles the earth, and the satellite's path does not close: in one period earth and moon turn 2.72 times around their center of mass.

## What it showcases

- **Step-size control with `DORMAND_PRINCE_5`.** The integrator estimates the error of every step and takes the longest step that meets the tolerance: steps of 1e-4 at the moon and of 6e-2 far out, a factor of almost 600 (see [choosing the integrator](../../docs/csfmu_gettingStarted.md#choosing-the-integrator)).
- **The tolerance of the integration tool.** The tolerance given to `fmi2SetupExperiment` sets the accuracy. fmpy passes it on with `relative_tolerance` (see [integration](../../docs/csfmu_supportedModels.md#integration)).

## The model

```
D1  = ((x + mu)^2 + y^2)^(3/2)
D2  = ((x - mu')^2 + y^2)^(3/2),   mu' = 1 - mu
x'' = x + 2*y' - mu'*(x + mu)/D1 - mu*(x - mu')/D2
y'' = y - 2*x' - mu'*y/D1 - mu*y/D2
```

The earth is at `(−mu, 0)`, the moon at `(1 − mu, 0)`. The terms `+2y'` and `−2x'` come from the rotation of the coordinates.

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `mu` | parameter (fixed) | 0.012277471 | mass of the moon, relative to earth and moon together |
| `px`, `py` | outputs | | position of the satellite |
| `x`, `y`, `vx`, `vy` | states | 0.994, 0, 0, −2.0015851063790825 | position and velocity |

It lives in [`src/models/arenstorf_orbit/`](../../src/models/arenstorf_orbit/). `variables.c` selects the integrator with step-size control; `maxStepSize` only caps its steps and is never reached:

```c
.integrator  = &DORMAND_PRINCE_5,
.maxStepSize = 1.0,
```

## Run it

```bash
uv run csfmu build arenstorf_orbit
uv run python examples/arenstorf_orbit/example_arenstorf_orbit.py
uv run python examples/arenstorf_orbit/example_arenstorf_orbit.py --save docs/figures/arenstorf_orbit.gif
```

The script simulates both tolerances over three periods, with 400 communication points per period. The view from outside is computed from the model's coordinates: they turn counterclockwise once every `2π`, so a point `(x, y)` is turned back by the angle `t`, `X = x·cos t − y·sin t`, `Y = x·sin t + y·cos t`.

## What to look for

- **The tolerance decides how long the orbit holds.** The script prints the distance of the state from the start after each period:

  | Tolerance | 1 period | 2 periods | 3 periods |
  |-----------|----------|-----------|-----------|
  | 1e-9 | 2.3e-6 | 9.5e-4 | 0.29 |
  | 1e-6 | 3.1e-3 | 0.38 | 1.86 |

  The orbit amplifies every error at each pass of the moon. The 1e-6 satellite follows the orbit for two periods and leaves it in the third, while the 1e-9 one stays within 2.4e-3 of it (in position).
- **Why a fixed step fails here.** The satellite passes the moon at a distance of 0.0063. That pass takes about 0.003 time units, a twentieth of the steps that suffice far out. A fixed step must be that short everywhere: with `RUNGE_KUTTA_4` and the same number of evaluations of the state equation as `DORMAND_PRINCE_5` needs (1286 at tolerance 1e-6), the satellite misses its start by 61 after one period, because it is thrown off course at the first pass of the moon.
