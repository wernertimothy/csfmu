# A stiff tire in real time: `tire`

![A wheel on a road, seen from the side: it starts at rest, is driven up to 20 m/s and braked to rest again. Two arrows compare the car's speed with the speed of the tread, a red arrow at the contact patch shows the tire force, a green arc the drive torque, and the brake caliper darkens with the brake torque. Next to it the Magic Formula curve, the tire force over the slip, with a red dot: it climbs the driving side, comes back to 0 when the drive stops, runs over the peak to a slip of -1 when the wheel locks at 4.51 s, and comes back to the stable side after the brake is eased at 5 s. Below the speeds, the slip, the forces and the torques over 8.5 s](../../docs/figures/tire.gif)

A car starts from rest, accelerates and brakes to rest again. Its tire is an FMU, and the car is a Python script around it that does what a real-time test bench does: every millisecond it gives the tire the car's speed and the torques, steps the FMU by 1 ms and moves the car by the force it gets back. The driver ramps the drive torque up, lets go at 3 s, and from 3.5 s ramps the brake up beyond what the tire can take, so that the wheel locks and slides; at 5 s the driver eases off.

- The FMU integrates the wheel and the tire with **`LINEARLY_IMPLICIT_EULER`** in fixed steps of 1 ms. Every step costs the same: one evaluation of the state equation and one 3×3 linear system, because the model provides its Jacobian.
- The tire runs with relaxation lengths of 1 mm, which makes it **stiff**: at 20 m/s its slip settles at |v|/σ = 20 000 1/s, and at rest it holds the wheel like a spring of 6.4·10⁷ N/m. An explicit method fails on it at the same step (with `RUNGE_KUTTA_4` its states grow without bound within 0.08 s, see the model's C test); the linearly implicit Euler method steps over the fast dynamics, from standstill through the locked wheel back to rest.
- The animation shows the **slip** and the **tire force**: at the wheel the speed of the car against the speed of the tread, and the force at the contact patch; on the Magic Formula curve, where the tire works; below, over time, with the drive and brake torques.

## The model

A wheel with its tire. It gets the velocities of the wheel hub `v_x`, `v_y`, the load `F_z` and the drive and brake torques, and integrates the wheel spin `omega` and the deflections `u_x`, `u_y` of the contact patch:

```
d omega/dt = (T_drive - T_brake*tanh(omega/omega_eps) - r*F_x)/J
d u_x/dt   = (r*omega - v_x) - |v_x|*u_x/sigma_x
d u_y/dt   = -v_y - |v_x|*u_y/sigma_y
```

The slips are the deflections over the relaxation lengths, `slip_x = u_x/sigma_x` and `slip_y = u_y/sigma_y` (plus a damping below 1 m/s, so that the wheel comes to rest); in the steady state `slip_x = (r*omega - v_x)/|v_x|`. The force follows the simplified Magic Formula along the combined slip `s = |(slip_x, slip_y)|`, with a peak that falls with the load:

```
F = mu(F_z)*F_z*sin(C*atan(B*s)),   mu(F_z) = mu0 + mu1*(F_z - Fz0)/Fz0
```

The relaxation lengths decide how fast the slip follows: by default 0.3 m and 0.5 m of travel, where the model is not stiff; the shorter, the stiffer. The model provides its Jacobian and does not depend on time:

```c
.getJacobian       = tireJacobian,
.getTimeDerivative = zeroTimeDerivative,
.integrator        = &LINEARLY_IMPLICIT_EULER,
.maxStepSize       = 1e-3,
```

It lives in [`src/models/tire/`](../../src/models/tire/).

## Run it

```bash
uv run csfmu build tire
uv run python examples/tire/example_tire.py
uv run python examples/tire/example_tire.py --save docs/figures/tire.gif
```

The script sets `sigma_x = sigma_y = 0.001`, closes a quarter of the car (`m = F_z/g` = 408 kg) around the FMU in steps of 1 ms from standstill, and prints what happens: driving, the largest force 3221 N at a slip of 0.066 and a top speed of 19.79 m/s; braking, the largest force 4000 N (`mu*F_z`) at 4.373 s at a slip of -0.150; the wheel locked from 4.512 s to 5.001 s; back on the stable side at 5.091 s; the car at rest at 7.511 s, after 70.5 m.

## What to look for

- While the drive torque rises, the tread runs a little faster than the car (slip 0.066 at 1000 N·m) and the force follows the torque. It stays slightly below `T_drive/r`: part of the torque speeds up the wheel itself.
- When the drive stops, the slip and the force drop to 0 within milliseconds, and the car coasts.
- Up to the peak the tire gives what the brake asks, the tread a little slower than the car. Past the peak the tire gives less, the brake wins, and the wheel locks within 0.14 s: its spokes stand still, the slip is -1, and the tire slides with 0.71 of its largest force.
- At 5 s the driver eases off to 600 N·m, less than the 850 N·m the sliding tire puts on the wheel: the tire spins the wheel up again, over the peak back to the stable side within 0.09 s.
- At rest the speeds and the force are 0 and stay there.
