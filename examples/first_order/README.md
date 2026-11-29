# The smallest model, run three ways: `first_order`

![A tank fills while the input is on and drains when it is off; next to it the output is traced along the analytic solution](../../docs/figures/first_order.gif)

The `first_order` model is a first-order lag (PT1), the simplest dynamical system there is. The animation shows it as a tank: water flows in with `k·u` and out through a valve in proportion to the level `y`, so the level approaches `k·u` with the time constant `tau`. The input is on for 0.75 s and then off, so the tank fills and drains again. Next to the tank, the output of the FMU is traced along the analytic solution.

## What it showcases

- **A complete model in three small files.** One parameter set, one input, one output, one state: the structure every csfmu model has (see [how to add your own model](../../docs/csfmu_gettingStarted.md#how-to-add-your-own-model)).
- **A fixed-step integrator.** `FORWARD_EULER` with `maxStepSize = 1e-3`: every communication step is cut into equal steps of at most 1 ms (see [choosing the integrator](../../docs/csfmu_gettingStarted.md#choosing-the-integrator)).
- **Three ways to run a model built with csfmu:**
  1. the FMU from Python with fmpy (`example_first_order.py`),
  2. the FMU from C, through the FMI 2.0 functions (`example_fmu.c`),
  3. the model from C without FMI: `simulateTo()` advances it exactly as the FMU does in `fmi2DoStep` (`example_model.c`).

## The model

```
tau * dx/dt = -x + k*u
          y = x
```

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `tau` | parameter | 0.15 s | time constant |
| `k` | parameter | 1.0 | static gain |
| `u` | input | 0.0 | input signal |
| `y` | output | | output, equal to the state |
| `x` | state | 0.0 | state of the lag |

It lives in [`src/models/first_order/`](../../src/models/first_order/):

- `variables.h`: the structs `Params`, `Inputs`, `Outputs` and `States`;
- `equations.c`: the state equation `dx/dt = (-x + k*u)/tau` and the output equation `y = x`;
- `variables.c`: the variable table and the model definition, with
  ```c
  .integrator  = &FORWARD_EULER,
  .maxStepSize = 1e-3,
  ```

## Run it

### Python

```bash
uv run csfmu build first_order
uv run python examples/first_order/example_first_order.py
uv run python examples/first_order/example_first_order.py --save docs/figures/first_order.gif
```

The script switches the input with an input table for fmpy: `u = 1` until 0.75 s, then `u = 0`. Without `--save` it shows the animation in a window; with it, it writes the GIF instead.

### C

The two C programs are built together with the model ([`CMakeLists.txt`](CMakeLists.txt) of this folder, only for `-DMODEL=first_order`), so `uv run csfmu build first_order` builds them, too. Both simulate 1 s with `u = 1` in steps of 0.01 s and print the output:

```bash
./build/first_order/examples/first_order/example_model   # the model, without FMI
./build/first_order/examples/first_order/example_fmu     # the FMU, through the FMI 2.0 functions
```

`example_model` creates the model instance with `newModel()`, sets its parameters through the `Params` struct, and calls `simulateTo()` for every step:

```
t = 0.00, y = 0.00
t = 0.01, y = 0.06
t = 0.02, y = 0.13
...
t = 0.99, y = 1.00
t = 1.00, y = 1.00
```

`example_fmu` instantiates the FMU with `fmi2Instantiate`, steps it with `fmi2DoStep`, and reads the output with `fmi2GetReal`. Its logger prints what the FMU reports:

```
[logEvents] csfmu : FMU instantiated. No resource folder.
[logEvents] csfmu : FMU Experiment set up. Start = 0.0000. End = 1.0000. Tolerance = 1e-06 (default).
[logEvents] csfmu : FMU entered initialization mode.
[logEvents] csfmu : FMU initialized.
[logEvents] csfmu : Logging switched off.
t = 0.00, y = 0.00
t = 0.01, y = 0.06
...
t = 1.00, y = 1.00
[logEvents] csfmu : Log level set.
[logEvents] csfmu : FMU was terminated.
[logEvents] csfmu : FMU will be freed from memory.
```

Both print the same numbers: the FMU runs the same `simulateTo()` inside `fmi2DoStep`.

## What to look for

- The output follows the analytic solution `y = k·(1 − e^(−t/tau))` while the tank fills and `y = y(0.75)·e^(−(t − 0.75)/tau)` while it drains. The script prints the largest deviation, `1.2e-3`: the error of forward Euler with steps of 1 ms. Forward Euler is of order 1, so the deviation shrinks in proportion to `maxStepSize`.
- After about `5·tau = 0.75 s` the tank is practically full (99 %): that is why the input is switched off there.
