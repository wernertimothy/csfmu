# The smallest model, run three ways: `first_order`

![A tank whose inflow opens and closes evenly; next to it the output is traced along the analytic solution; below, two masters that set the input every 0.15 s, one holding it and one with its derivative](../../docs/figures/first_order.gif)

The `first_order` model is a first-order lag (PT1), the simplest dynamical system there is. The animation shows it as a tank: water flows in with `k·u` and out through a valve in proportion to the level `y`, so the level approaches `k·u` with the time constant `tau`. The inflow opens evenly until 0.75 s and closes again until 1.5 s, so the level rises and falls, a little behind it. Next to the tank, the output of the FMU is traced along the analytic solution.

Below, two co-simulation masters that exchange values with the FMU only every 0.15 s. Both set the input at every communication point; the second one also sets its time derivative. The middle panel shows the input the model sees with each, the bottom panel the output each master reads.

## What it showcases

- **A complete model in three small files.** One parameter set, one input, one output, one state: the structure every csfmu model has (see [how to add your own model](../../docs/csfmu_gettingStarted.md#how-to-add-your-own-model)).
- **A fixed-step integrator.** `FORWARD_EULER` with `maxStepSize = 1e-3`: every communication step is cut into equal steps of at most 1 ms (see [choosing the integrator](../../docs/csfmu_gettingStarted.md#choosing-the-integrator)).
- **Three ways to run a model built with csfmu:**
  1. the FMU from Python with fmpy (`example_first_order.py`),
  2. the FMU from C, through the FMI 2.0 functions (`example_fmu.c`),
  3. the model from C without FMI: `simulateTo()` advances it exactly as the FMU does in `fmi2DoStep` (`example_model.c`).
- **An input set with its derivative.** A master that sets the time derivative of an input next to its value (`fmi2SetRealInputDerivatives`) makes the FMU move the input linearly over the step, `u(t_k) + (t − t_k)·du/dt(t_k)`, instead of holding it (see [the reference](../../docs/csfmu_fmi2Reference.md#fmi2setrealinputderivatives)).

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

The script gives fmpy the input as a table with the three corners of the triangle, `(0 s, 0)`, `(0.75 s, 1)` and `(1.5 s, 0)`; fmpy sets the value of the table at every output point. The two masters at the bottom step the FMU themselves, with `FMU2Slave` from fmpy:

```python
fmu.setReal([vr_u], [u_k])
fmu.setRealInputDerivatives([vr_u], [1], [dudt_k])  # only the second master
fmu.doStep(currentCommunicationPoint=t_k, communicationStepSize=0.15)
```

Without `--save` it shows the animation in a window; with it, it writes the GIF instead.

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

- The output follows the analytic solution, a little behind the input: the response to a ramp `u = r·t` is `g(t) = k·r·(t − tau + tau·e^(−t/tau))`, which after a few `tau` runs parallel to `k·r·t`, `tau` behind it. The triangle is the ramp from 0 minus twice the ramp from 0.75 s, so `y(t) = g(t) − 2·g(t − 0.75)`.
- The script prints the largest deviation of the top run, `6.1e-3`. fmpy sets the input at every output point, 0.01 s apart, and the FMU holds it between them: the input lags by half an interval on average, and the output by about `k·r·0.01/2 = 6.7e-3`.
- With steps of 0.15 s the held input is a staircase, and the output read at the communication points lags far behind: up to `0.115`. With its derivative the model sees the triangle itself, and the output stays on the analytic solution, up to `4.8e-4` off: the error of forward Euler with steps of 1 ms. The script prints both.
- The peak at 0.75 s is a communication point: there the second master switches the derivative from up to down, and the input of the model turns exactly at the peak.
