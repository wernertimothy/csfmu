# A mass matrix: `double_pendulum_on_cart`

![Two carts on rails, each with a double pendulum, released from the same large swing; the lower masses draw fading red traces. The undamped pendulum on the left tumbles chaotically for the whole 10 s, the damped one on the right settles towards hanging. Below, over 10 s: the energy of the undamped pendulum is a flat line, the energy of the damped one falls in steps from 13 J to 1 J](../../docs/figures/double_pendulum_on_cart.gif)

A double pendulum hangs from a cart that rolls freely on a rail. Released from a large swing, it moves chaotically: the trace of the lower mass never repeats. On the right the same pendulum has friction in both pivots.

- The model writes its **equations of motion with a mass matrix**, `M(q)·q'' = f(q, q', F)`, as Lagrange's equations give them. It computes `M(q)` and `f`, and never solves for the accelerations itself: the FMU does.
- The plot shows that the solution is right: without damping the energy **stays constant**. The friction torques are forces like gravity, so they only add to `f`, and `M(q)` stays as it is. With them the energy falls in steps, wherever the rods whip past each other.

## The model

Two point masses `m1`, `m2` on massless rods `l1`, `l2`, the angles measured from hanging down, `q = (x, theta1, theta2)`:

```
       [ M+m1+m2          (m1+m2)*l1*c1    m2*l2*c2     ]
M(q) = [ (m1+m2)*l1*c1    (m1+m2)*l1^2     m2*l1*l2*c12 ]
       [ m2*l2*c2         m2*l1*l2*c12     m2*l2^2      ]
```

with `c_i = cos(theta_i)` and `c12 = cos(theta1 - theta2)`. The right-hand side `f` holds the centrifugal forces, gravity, the force `F` on the cart and the friction in the pivots, `b1` (cart to first rod) and `b2` (between the rods), both 0 by default. The state equation writes `f`, a second function writes the mass matrix, and the definition names both (see [mass matrix](../../docs/csfmu_gettingStarted.md#mass-matrix)). The six states have the mass matrix `blockdiag(I, M(q))`: the positions come first and change with their velocities, so the function writes only `M(q)`, the block from the fourth state `v` on:

```c
.getStateDerivatives  = doublePendulumOnCartSystem,      /* f */
.getMassMatrix        = doublePendulumOnCartMassMatrix,  /* M(q) */
.massMatrixFirstState = 3,                               /* x, theta1, theta2 have unit rows */
```

It lives in [`src/models/double_pendulum_on_cart/`](../../src/models/double_pendulum_on_cart/).

## Run it

```bash
uv run csfmu build double_pendulum_on_cart
uv run python examples/double_pendulum_on_cart/example_double_pendulum_on_cart.py
uv run python examples/double_pendulum_on_cart/example_double_pendulum_on_cart.py --save docs/figures/double_pendulum_on_cart.gif
```

The script simulates the FMU twice for 10 s from `theta1 = theta2 = 2.5` rad without a force, with a communication step of 0.01 s: with `b1 = b2 = 0` and with `b1 = b2 = 0.02` N·m·s. It computes the energy and the momentum from the positions and velocities of the masses, not from `M(q)`. Without damping the energy changes by at most 3.2e-7 J of 13.25 J, the accuracy of `RUNGE_KUTTA_4` at its step of 1e-3 s. With damping it falls to 1.10 J.

## What to look for

- Both carts rock back and forth, although no force acts on them: the pendulum pushes them. The momentum of each system stays 0, with damping too, because the friction acts between the bodies.
