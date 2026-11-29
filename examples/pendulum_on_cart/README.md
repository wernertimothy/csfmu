# A nonlinear model in C++: `pendulum_on_cart`

![A cart with a hanging pendulum is pushed for half a second, rolls on while the pendulum swings, and is braked to a standstill one swing later; below, the cart position and the pendulum angle are traced](../../docs/figures/pendulum_on_cart.gif)

A pendulum hangs from a cart on a rail. A force of 5 N pushes the cart for half a second (the orange arrow). The cart rolls on, and the pendulum swings, exchanging momentum with the cart. From 1.45 s an equal force in the opposite direction (the purple arrow) brakes the cart to a standstill, and the pendulum comes almost to rest with it. The view follows the cart; below it, the cart position and the pendulum angle are traced over time.

## What it showcases

- **Equations written in C++.** The state and output equations are in `equations.cpp`, written as a C++ class; csfmu compiles C or C++ equations, whichever the model folder has (see [C++ models](../../docs/csfmu_gettingStarted.md#c-models)).
- **A nonlinear system of four states**, derived with Lagrangian mechanics, with large swings of more than 50°.
- **An input that the integration tool switches.** The force `F` is a table of pulses (push, then brake) that fmpy sets between communication steps, exactly at the switching times.

## The model

```
x_ddot  = (F + m*sin(th)*(l*th_dot^2 + g*cos(th))) / (M + m*sin^2(th))
th_ddot = (-F*cos(th) - m*l*th_dot^2*cos(th)*sin(th) - (M+m)*g*sin(th)) / (l*(M + m*sin^2(th)))
```

with the angle `theta` measured from hanging down.

| Variable | Role | Start value | Meaning |
|----------|------|-------------|---------|
| `M` | parameter | 1.0 kg | mass of the cart |
| `m` | parameter | 0.1 kg | mass of the pendulum |
| `l` | parameter | 0.5 m | length of the pendulum |
| `g` | parameter | 9.81 m/s² | gravity |
| `F` | input | 0.0 N | force on the cart |
| `x`, `theta` | outputs | | cart position, pendulum angle |
| `state_x`, `state_x_dot`, `state_theta`, `state_theta_dot` | states | 0, 0, 0.1 rad, 0 | positions and velocities |

It lives in [`src/models/pendulum_on_cart/`](../../src/models/pendulum_on_cart/): the equations in `equations.cpp`, the variable table and the model definition in `variables.c` (always C), with `RUNGE_KUTTA_4` and `maxStepSize = 1e-3`.

## Run it

```bash
uv run csfmu build pendulum_on_cart
uv run python examples/pendulum_on_cart/example_pendulum_on_cart.py
uv run python examples/pendulum_on_cart/example_pendulum_on_cart.py --save docs/figures/pendulum_on_cart.gif
```

The script gives the force to fmpy as an input table (5 N until 0.5 s, −5 N from 1.45 s to 1.95 s, else 0), simulates 10 s and shows the animation in a window; with `--save` it writes the GIF instead.

## What to look for

- **Momentum is conserved between the forces.** While no horizontal force acts, the horizontal momentum of cart and pendulum together, `p = (M+m)·x_dot + m·l·cos(theta)·theta_dot`, stays constant. The script computes it from the states: `2.500000 N.s` between push and brake, the impulse of the push `F·0.5 s`, and 0 after the brake (`−7e-15`, rounding). So the cart stops travelling, at 3.30 m.
- **When to brake matters.** The brake takes back the momentum whenever it comes, but it also kicks the pendulum. The pendulum swings with a period of about 1.45 s (at these amplitudes), and the brake starts one period after the push began: its kick is in antiphase to the swing the push started and cancels it. The swing drops from 52.4° to 6.3°, and the cart rocks by only 1 cm (3.295 to 3.305 m). Braking at 2.0 s instead, the kick comes in phase with the swing and throws the pendulum to about 97°. Change `BRAKE` in the script to try it.
