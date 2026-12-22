# State events: `bouncing_ball`

![Three balls with the coefficients of restitution 0.8, 0.7 and 0.5 are dropped from 1 m side by side and bounce until they rest, after 38, 24 and 13 impacts; on the right, their heights over time, and the count of their impacts as a staircase whose steps get ever shorter and pile up just before the time where the impacts would accumulate (dashed)](../../docs/figures/bouncing_ball.gif)

Three balls are dropped from 1 m at the same moment. They differ only in their coefficient of restitution `e`: at every impact a ball leaves the floor with `e` times the speed it hit it with, so it keeps `e²` of its energy. The ball with `e = 0.8` (blue) bounces longest, the one with `e = 0.5` (red) comes to rest first. Every impact is a **state event**: the FMU finds it inside its communication steps, ends the integration there, and the model's event update bounces the ball back.

Each flight is `e` times shorter than the one before. So the impacts come ever faster, and they would add up to a finite time, the **accumulation time** `t_inf`: infinitely many impacts before `t_inf`, a Zeno behavior no simulation can finish. The model ends it: a ball that would leave the floor slower than `v_min = 1 mm/s` comes to rest.

- **Left: the three balls.** Under each, the number of its impacts so far, and "at rest" once it rests.
- **Top right: the heights over time.** Each bounce reaches `e²` times the height of the one before.
- **Bottom right: the count of the impacts** over time, from the discrete state `bounces`. Its steps get ever shorter and pile up just before `t_inf` (dashed), where the count would grow without bound; `v_min` stops it at 38, 24 and 13 impacts.

## What it showcases

- **State events.** The model describes the floor by an event indicator, `z = −h`. While the ball is above the floor (or on it), `z <= 0`; when it goes below, `z > 0`. The FMU compares the domain of `z` after every integration step and, when it has changed, finds the time of the change to within `1e-11·t`, inside the communication step (see [state events](../../docs/csfmu_gettingStarted.md#state-events)).
- **A reset in the event update.** At the impact the event update sets the velocity to `−e` times the speed of impact and the ball back on the floor (`h = 0`): the states jump, and the integration starts again from there. The update finds the ball just below the floor, so it takes the speed of impact from the energy, `v−² = v² + 2·g·h`: the speed the ball had at the floor.
- **Discrete states that record the events.** The event update counts the impacts (`bounces`, an `int`), keeps the time of the last one (`t_impact`, a `double`) and sets `resting` (a `bool`) when the ball comes to rest. The integration tool reads them like any other variable.
- **The sign of the indicator.** With `z = −h` the ball put back on the floor (`z = 0`) counts as above it, so every flight starts in `z <= 0` and ends in `z > 0`. That is why the FMU finds the last impacts, a quarter of a millisecond apart, with integration steps of 10 ms.
- **A tunable parameter set from Python.** The script sets `e` with fmpy's `start_values`, before the initialization.
- **The same result for any communication step.** The impacts are found inside the steps, so a longer communication step changes nothing.

## The model

```
dh/dt = v
dv/dt = -g                       (both 0 once the ball rests)

at an impact (z = -h changes from z <= 0 to z > 0, with v < 0):
    v+ = -e*v-,  h+ = 0          the ball rests instead if v+ < v_min
    v- = -sqrt(v^2 + 2*g*h)      the speed at the floor, from where the impact is found (h <= 0)
```

Dropped from `h0` at rest, the ball hits the floor at

```
t_1 = sqrt(2*h0/g),   t_(n+1) = t_n + 2*e^n*v_1/g,   v_1 = sqrt(2*g*h0)
t_inf = t_1 + 2*v_1*e/(g*(1 - e))
```

and comes to rest at the first impact after which `e^n*v_1 < v_min`.

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `g` | parameter | 9.81 m/s² | gravitational acceleration |
| `e` | parameter | 0.7 | coefficient of restitution (set to 0.8, 0.7 and 0.5 here) |
| `v_min` | parameter | 1e-3 m/s | speed below which the ball rests instead of bouncing |
| `height`, `velocity` | outputs | | height and velocity of the ball |
| `h`, `v` | states | 1 m, 0 | height above the floor (the start: the height the ball is dropped from), velocity, positive upwards |
| `bounces`, `resting`, `t_impact` | discrete states | 0, false, 0 | number of impacts, at rest, time of the last impact |

It lives in [`src/models/bouncing_ball/`](../../src/models/bouncing_ball/), integrated with `RUNGE_KUTTA_4` and `maxStepSize = 0.01`, which is exact on the parabolas between the impacts. The event indicator and the event update are two functions of the model:

```c
void bouncingBallEventIndicators(modelInstance* model)
{
    const States* x = (const States*)model->states;

    model->eventIndicators[0] = -x->h;  /* z <= 0: on or above the floor, z > 0: below it */
}
```

and the model definition names them:

```c
.eventUpdate             = bouncingBallEventUpdate,
.numberOfEventIndicators = 1,
.getEventIndicators      = bouncingBallEventIndicators,
```

## Run it

```bash
uv run csfmu build bouncing_ball
uv run python examples/bouncing_ball/example_bouncing_ball.py
uv run python examples/bouncing_ball/example_bouncing_ball.py --save docs/figures/bouncing_ball.gif
```

The script simulates the FMU three times, with `e` = 0.8, 0.7 and 0.5, over 4.5 s with a communication step of 0.01 s, and compares every impact time the FMU reports with the exact one. Then it simulates the ball with `e = 0.7` once more with communication steps of 0.1 s and of 4.5 s, one step over the whole run. It shows the animation in a window; with `--save` it writes the GIF instead.

The animation at the top of the [repository README](../../README.md), one ball and the dashed trace of its path on a transparent background, comes from `make_README_gif.py` (`uv run python examples/bouncing_ball/make_README_gif.py`): an animated PNG, whose alpha channel lets the ball blend into GitHub's light and dark background.

## What to look for

- **Every impact, at its exact time.** The script prints:

  | `e` | Impacts (exact) | Last impact (exact) | `t_inf` | Largest error of an impact time |
  |-----|-----------------|---------------------|---------|---------------------------------|
  | 0.8 | 38 (38) | 4.062775 s (4.062775 s) | 4.0637 s | 5.2e-10 s |
  | 0.7 | 24 (24) | 2.558057 s (2.558057 s) | 2.5586 s | 2.0e-10 s |
  | 0.5 | 13 (13) | 1.354350 s (1.354350 s) | 1.3546 s | 7.1e-11 s |

  The integrator is exact on the parabolas, and the speed of every rebound is exact, so the error is the one of the location: each impact is found at most `1e-11·t` late, and the next flight starts there, so the delays add up over the impacts. The ball with the most impacts has the largest error.
- **Ever faster impacts.** The count's steps get shorter by the factor `e` from one impact to the next. The last flights last about a quarter of a millisecond, a fortieth of an integration step. The balls come to rest 0.9 ms (`e = 0.8`), 0.6 ms (`e = 0.7`) and 0.2 ms (`e = 0.5`) before their `t_inf`.
- **Several impacts in one communication step.** The integration tool reads the FMU every 0.01 s, but the last impacts are closer together. Up to 7 (`e = 0.8`), 8 (`e = 0.7`) and 5 (`e = 0.5`) impacts fall into one communication step: the count jumps between two readings, and none of the impacts is lost.
- **The same result for any communication step.** For `e = 0.7` the script prints:

  | Communication step | Impacts | Last impact |
  |--------------------|---------|-------------|
  | 0.01 s | 24 | 2.5580572761 s |
  | 0.1 s | 24 | 2.5580572761 s |
  | 4.5 s (one step) | 24 | 2.5580572761 s |

  The last impact is the same to 1e-10 s, 2e-10 s after the exact value 2.5580572759 s: the delays of the location, added up. The FMU finds the events inside its steps, so the integration tool needs no communication point near them, and FMI 2.0 gives it no way to stop a step at an event anyway: it sees the effect of an impact at the next communication point.
- **Heights.** The first bounces reach 0.64 m, 0.49 m and 0.25 m: `e²` times the height of the drop, as the balls keep `e²` of their energy at every impact.
