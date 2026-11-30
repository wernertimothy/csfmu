# Chaos: `lorenz_attractor`

![Two runs of the Lorenz system from starts 1e-6 apart trace the butterfly-shaped attractor together, then end up on different wings; their distance stays near 1e-6 for 12 s and then grows in bursts to the size of the attractor](../../docs/figures/lorenz_attractor.gif)

In 1963 E. N. Lorenz reduced a model of convection in a layer of fluid heated from below to three equations, and found that their solutions never settle and never repeat. They circle one of two fixed points for a while, switch to the other, and fill a set shaped like the wings of a butterfly: the **Lorenz attractor**. Two solutions that start arbitrarily close separate exponentially. This is the *butterfly effect*: a tiny change of the start decides, after a while, which wing the solution is on. The movie shows two runs whose start values differ by 1e-6 in `x`, over 30 s:

- **Left: both trajectories, seen along the y-axis onto the x–z plane** (x to the right, z up), the classic picture of the butterfly. The orange run is drawn wider underneath the blue one, so it shows as an orange edge as long as both follow the same path.
- **Right: the distance between them**, on a log scale.

## What it showcases

- **Start values of states, set by the integration tool.** The states are published (as `state_x`, `state_y`, `state_z`), so their start values can be set like those of parameters. The script moves `state_x` with fmpy's `start_values`.
- **`DORMAND_PRINCE_5` on a chaotic model.** Its error follows the tolerance, and the script uses a tolerance of 1e-10, far below the difference of the starts. The divergence is therefore the model's own, not the integrator's (see [choosing the integrator](../../docs/csfmu_gettingStarted.md#choosing-the-integrator)).
- **The model of the tutorial.** [Getting started](../../docs/csfmu_gettingStarted.md#how-to-add-your-own-model) explains its three files step by step.

## The model

```
dx/dt = sigma*(y - x)
dy/dt = x*(rho - z) - y
dz/dt = x*y - beta*z
```

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `sigma` | parameter | 10 | Prandtl number |
| `rho` | parameter | 28 | Rayleigh number |
| `beta` | parameter | 8/3 | geometric factor |
| `x`, `y`, `z` | outputs | | equal to the states |
| `state_x`, `state_y`, `state_z` | states | 1, 1, 1 | intensity of the convection (`x`) and two temperature differences |

It lives in [`src/models/lorenz_attractor/`](../../src/models/lorenz_attractor/). Outputs and states use the same field names, so the states are published under names of their own with `STATE_AS`. `variables.c` selects the integrator with step-size control; `maxStepSize` only caps its steps and is never reached (its steps are at most 0.05 at the tolerance 1e-6):

```c
.integrator  = &DORMAND_PRINCE_5,
.maxStepSize = 0.1,
```

## Run it

```bash
uv run csfmu build lorenz_attractor
uv run python examples/lorenz_attractor/example_lorenz_attractor.py
uv run python examples/lorenz_attractor/example_lorenz_attractor.py --save docs/figures/lorenz_attractor.gif
```

The script simulates both starts over 30 s with 100 communication points per second. It prints when the distance exceeds 1e-3 and 1, and the rate at which it grows.

## What to look for

- **The distance does not grow at once.** For about 12 s both runs circle the same wing, and their distance stays near the 1e-6 they started with. It grows in bursts each time the runs pass close to the origin, where the flow decides which wing comes next. It exceeds 1e-3 at t = 18.3 and 1 at t = 25.2. By then the two runs are on different wings, up to 51 apart, the size of the attractor itself.
- **On average the growth is exponential.** From 1e-4 to 1e-1 the distance grows like `exp(0.88·t)`, close to the largest Lyapunov exponent of the Lorenz attractor, 0.906, the long-time average of that rate. Every digit of precision in the start buys only about 2.5 s of prediction (`ln 10 / 0.906`).
- **The shape is robust, the path is not.** Both runs fill the same butterfly: chaos makes the individual trajectory unpredictable, not the attractor. The tests in `tests/models/lorenz_attractor/` check what stays exact:
  - on the z-axis the solution is `z0·exp(−beta·t)`;
  - a mirrored start `(−x, −y, z)` gives the mirrored trajectory bit for bit, also after 30 s of chaos;
  - the fixed points stay where they are.
- **A two-state model could not do this.** Chaos needs at least three states: in the plane, a bounded solution can only settle on a fixed point or a closed loop (the Poincaré–Bendixson theorem). The [`van_der_pol`](../van_der_pol/) oscillator has two states, and all its solutions approach one closed loop, its limit cycle.
