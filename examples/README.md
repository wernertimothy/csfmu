# Examples

Every example showcases a feature of csfmu with one of the demo models (see [supported models](../docs/csfmu_supportedModels.md)). It lives in a folder named after its model, with a README that explains the model, how it is built and what to look for, and a script that simulates the FMU and shows it as an animation:

```bash
uv run csfmu build <model>
uv run python examples/<model>/example_<model>.py                                 # animation in a window
uv run python examples/<model>/example_<model>.py --save docs/figures/<model>.gif # animation to a file
```

| Example | Showcases |
|---------|-----------|
| [`first_order`](first_order/) | The smallest model, run three ways: the FMU from Python, the FMU from C through the FMI 2.0 functions, and the model from C without FMI (`simulateTo()`). A fixed-step integrator, `FORWARD_EULER` |
| [`mass_spring_damper`](mass_spring_damper/) | A second-order system written as two first-order states; outputs and states with the same names (`STATE_AS`); an input force |
| [`pendulum_on_cart`](pendulum_on_cart/) | A nonlinear model whose equations are written in C++ (`equations.cpp`); a push and a timed brake as input; conservation of momentum as a check |
| [`arenstorf_orbit`](arenstorf_orbit/) | Step-size control (`DORMAND_PRINCE_5`): the accuracy follows the tolerance the integration tool sets |

C programs of an example are built together with its model: `examples/<model>/CMakeLists.txt`, if the folder has one (`first_order` does).
