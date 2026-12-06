# A digital controller with discrete states: `digital_balancer`

![Three carts on rails one above the other balance an inverted pendulum each, with the same digital controller running at 50, 10 and 5 Hz. All three get the same push: at 50 Hz and 10 Hz the pendulum wobbles and comes back upright, at 5 Hz it leans beyond 30 degrees, the safety switch turns the motor off and the pendulum falls; below, the lean of the pendulums over time and the force of each motor as a staircase](../../docs/figures/digital_balancer.gif)

Each of the three carts balances an inverted pendulum. A digital controller inside the FMU samples the cart and the pendulum, computes the force of the motor and holds it until it runs again. All three carts use the same controller with the same gains, but it runs at different rates: at every sample hit (50 Hz), at every 5th (10 Hz) and at every 10th (5 Hz). The carts run on rails one above the other, along one fixed position axis, so you see how far each of them travels. At 0.5 s each cart gets the same push of 12 N for 0.1 s to the right (the orange arrow). The grey arrow under each cart is the force of its motor. The push moves each cart a little to the right (5 cm at 50 Hz), which tips its pendulum to the left; to catch it, the motor drives the cart to the left, under the pendulum (to −0.15 m at 50 Hz), and then back to the start.

- At **50 Hz** the pendulum leans by 5.7° and is upright again after 3 s.
- At **10 Hz** the same controller needs its full 15 N and lets the pendulum lean twice as far (11.3°), but it catches it.
- At **5 Hz** the force comes too late every time: the controller jumps between its limits of +15 N and −15 N, each correction overshoots, and the pendulum swings back and forth (−11°, +6°, −11°, +4°) without settling. Then a correction held for too long throws it the other way; when the controller runs at 1.8 s it leans beyond 30°, the safety switch turns the motor off, and the pendulum falls and comes to rest hanging down.

Below, the lean of the three pendulums over time, and the force of the three motors from 0.4 to 2.4 s: a staircase whose steps are as long as the controller holds its force.

## What it showcases

- **Discrete states of all three types.** The force the controller holds (`F_c`, a `double`), the number of sample hits so far (`n`, an `int`) and the safety switch (`armed`, a `bool`). They change only in the discrete update, at the sample hits every 0.02 s, and the state equation reads `F_c` like a parameter (see [discrete states](../../docs/csfmu_gettingStarted.md#discrete-states-and-sampled-data-update)).
- **The controller runs inside the FMU.** The integration tool only sets the push and reads the results. The FMU ends an integration step at every sample hit, so the force changes exactly at the hits, whatever the communication step size.
- **A rate divider.** The sample time is part of the model (0.02 s); the fixed `int` parameter `divider` makes the controller run at every `divider`-th hit, so one FMU runs at 50, 10 and 5 Hz. The script sets it with fmpy's `start_values`, before the initialization.
- **A latch.** The safety switch only ever turns the motor off: once `armed` is false, it stays false.
- **What the integration tool reads at a sample hit.** A hit at a communication point is processed at the start of the step that begins there. So the force read at the time the controller runs is still the old one, and the new one shows one communication step later. The script draws the force as a staircase that holds each value over the step before it (`drawstyle="steps-pre"`), so the steps begin exactly at the runs of the controller.

## The model

```
x''   = (F + m*l*omega^2*sin(psi) - m*g*sin(psi)*cos(psi) + (b/l)*cos(psi)*omega) / (M + m*sin^2(psi))
psi'' = (g*sin(psi) - cos(psi)*x'' - b*omega/(m*l)) / l

F = F_c + F_push
```

with the lean `psi` measured from upright (positive to the right) and a little friction `b` in the pivot, so that a fallen pendulum comes to rest. At every `divider`-th sample hit the controller runs:

```c
if (xd->armed && fabs(x->psi) > p->psi_max) {
    xd->armed = false;                     /* the safety switch, for good */
}
if (xd->armed) {
    double force = p->K_x * x->x + p->K_v * x->v + p->K_psi * x->psi + p->K_w * x->omega;
    xd->F_c = fmax(-p->F_max, fmin(p->F_max, force));
} else {
    xd->F_c = 0.0;
}
```

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `M`, `m`, `l`, `g` | parameters | 1 kg, 0.1 kg, 0.5 m, 9.81 m/s² | masses of cart and pendulum, length of the pendulum, gravity |
| `b` | parameter | 0.05 N·m·s | friction in the pivot |
| `K_x`, `K_v`, `K_psi`, `K_w` | parameters | 8.366, 9.813, 63.145, 12.980 | gains of the controller |
| `F_max` | parameter | 15 N | largest force of the motor |
| `psi_max` | parameter | 0.5236 rad (30°) | lean beyond which the safety switch turns the motor off |
| `divider` | parameter (fixed) | 1 | the controller runs at every `divider`-th sample hit |
| `F_push` | input | 0 N | force from outside |
| `x`, `psi`, `F` | outputs | | cart position, lean, force of the motor |
| `state_x`, `state_v`, `state_psi`, `state_omega` | states | 0 | positions and velocities |
| `F_c`, `n`, `armed` | discrete states | 0, 0, true | held force, number of sample hits, safety switch |

The gains are those of a discrete linear-quadratic regulator for the model linearized at upright, sampled at 50 Hz (weights `Q = diag(10, 1, 100, 1)` on `x, v, psi, omega` and `R = 0.1` on the force). It lives in [`src/models/digital_balancer/`](../../src/models/digital_balancer/), with `RUNGE_KUTTA_4` and `maxStepSize = 1e-3`; the discrete update and its grid are part of the model definition:

```c
.discreteUpdate = digitalBalancerUpdate,
.sampleTime     = 0.02,
.sampleOffset   = 0.0,
```

## Run it

```bash
uv run csfmu build digital_balancer
uv run python examples/digital_balancer/example_digital_balancer.py
uv run python examples/digital_balancer/example_digital_balancer.py --save docs/figures/digital_balancer.gif
```

The script simulates the FMU three times, with `divider` 1, 5 and 10, each with the push as an input table, over 6 s with a communication step of 0.01 s. It shows the animation in a window; with `--save` it writes the GIF instead. Before that, it computes from the linearized model how far the controller can be slowed down.

## What to look for

- **The staircase.** The script finds the force changing every 0.02 s at 50 Hz, every 0.1 s at 10 Hz and every 0.2 s at 5 Hz: only when the controller runs, never in between, although the integration tool reads the FMU every 0.01 s.
- **Held for longer, the same force comes too late.** Between two runs the controller does not see the pendulum. The script computes the closed loop of the linearized model for every divider: the largest eigenvalue stays inside the unit circle up to divider 6 (8.3 Hz, 0.855) and leaves it at divider 7 (7.1 Hz, 1.278) and beyond (3.33 at 5 Hz). The pendulum falls by itself with a time constant of about 0.2 s, as long as the 5 Hz controller holds its force.
- **The limit of the motor.** At 50 Hz the force stays below 12.3 N. At 10 Hz it reaches the limit of 15 N right after the push, and the cart travels further (0.27 m instead of 0.15 m) before it returns to the start.
- **The safety switch.** At 5 Hz the controller runs at 1.80 s with the pendulum beyond 30°, and the motor stays off from then on. The force read at 1.80 s is still the old one; from 1.81 s it is 0 (the hit belongs to the step that starts there). The pendulum falls and comes to rest hanging down at 179.7°, slowed by the friction in its pivot, and the cart rolls off to −0.38 m.
