# Examples

Every example showcases a feature of csfmu with one of the demo models (see [supported models](../docs/csfmu_supportedModels.md)). It lives in a folder named after its model, with a README that explains the model, how it is built and what to look for, and a script that simulates the FMU and shows it as an animation:

```bash
uv run csfmu build <model>
uv run python examples/<model>/example_<model>.py                                 # animation in a window
uv run python examples/<model>/example_<model>.py --save docs/figures/<model>.gif # animation to a file
```

| Example | Showcases |
|---------|-----------|
| [`first_order`](first_order/) | The smallest model, run three ways: the FMU from Python, the FMU from C through the FMI 2.0 functions, and the model from C without FMI (`simulateTo()`). A fixed-step integrator, `FORWARD_EULER`; an input set with its time derivative, with which the input moves linearly over a step of 0.15 s instead of being held |
| [`mass_spring_damper`](mass_spring_damper/) | A second-order system written as two first-order states; outputs and states with the same names (`STATE_AS`); an input force; the time derivative of an output, with which a master that communicates every 0.5 s extrapolates the position instead of holding it |
| [`pendulum_on_cart`](pendulum_on_cart/) | A nonlinear model whose equations are written in C++ (`equations.cpp`); a push and a timed brake as input; conservation of momentum as a check |
| [`arenstorf_orbit`](arenstorf_orbit/) | Step-size control (`DORMAND_PRINCE_5`): the accuracy follows the tolerance the integration tool sets |
| [`lorenz_attractor`](lorenz_attractor/) | Chaos, the butterfly effect: two starts 1e-6 apart, set from Python as start values of the states, end up on different wings of the attractor (`DORMAND_PRINCE_5`) |
| [`digital_balancer`](digital_balancer/) | Discrete states of all three types in a digital controller inside the FMU: an inverted pendulum on a cart, balanced at 50, 10 and 5 Hz (an `int` rate divider) after the same push. The force is a staircase that changes only at the sample hits; the slowest controller loses the pendulum and its safety switch (a `bool` latch) turns the motor off |
| [`bouncing_ball`](bouncing_ball/) | State events: three balls with different coefficients of restitution bounce until they rest, after 38, 24 and 13 impacts. The FMU finds every impact inside its communication steps, up to 8 within one, at its exact time to 4e-9 s; the impacts come ever faster and would accumulate at a finite time, which the model ends with a minimum speed. Discrete states count the impacts and record the last one |
| [`rc_network_dae`](rc_network_dae/) | Algebraic equations: a capacitor charged through three resistors. The node voltage is solved from the current balance at the node and jumps when the source steps; the capacitor voltage, a state, follows smoothly |
| [`double_pendulum_on_cart`](double_pendulum_on_cart/) | A mass matrix: a double pendulum on a cart, written as `M(q)·q'' = f` and solved for the accelerations by the FMU. Undamped it moves chaotically with its energy constant; with friction in the pivots, a force that only adds to `f`, the same pendulum settles |
| [`van_der_pol`](van_der_pol/) | A limit cycle that every start ends on (`mu = 1`), and the same model stiff (`mu = 1000`) with an implicit integrator (`ROS34PW2`) and the Jacobian of the model: steps of up to 1 s where an explicit method would need 1e-3 s; a fixed parameter and start values set before the initialization; the cost of every communication step, read from the log category `logStatistics` |
| [`tire`](tire/) | A stiff model in real time: a tire FMU stepped by a fixed-step implicit integrator (`LINEARLY_IMPLICIT_EULER`, 1 ms, one evaluation per step), closed around a car in Python as on a test bench. From standstill the drive torque accelerates the car, then the brake ramps past the tire's peak, the wheel locks and spins up again, and the car comes to rest; the slip, the tire force and the torques move along the Magic Formula curve and over time |

C programs of an example are built together with its model: `examples/<model>/CMakeLists.txt`, if the folder has one (`first_order` does).
