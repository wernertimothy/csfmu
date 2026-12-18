[![A ball bounces on the ground, ever lower and faster, until it rests, and leaves a dashed trace of its path: the bouncing_ball demo model, simulated by its FMU](docs/figures/bouncing_ball_header.png)](examples/bouncing_ball/)

# csfmu

**A template for synchronous FMI 2.0 Co-Simulation FMUs written in C.**

> **Note**: FMI 3.0 implementation is currently **deferred** until FMI 2.0 implementation is complete. 

---

csfmu provides a self-contained implementation of the FMI 2.0 Co-Simulation interface in C, designed for a fast and easy integration of your custom models. It follows the FMI 2.0.5 specification, a maintenance release of FMI 2.0.

Key features:
- **Plug-and-play model interface**: Add your model without modifying the FMU code
- **FMU-agnostic design**: Models can be tested and simulated independently
- **Declare variables once**: Parameters, inputs, outputs and states are plain C struct fields (`double`, `int` or `bool`, and strings for parameters), in any order; the `modelDescription.xml` is generated
- **Build-time model selection**: Choose your model via CMake build options
- **Data files included**: Files in your model's `resources/` folder are packed into the FMU and can be read when the initialization finishes
- **Extensible architecture**: It's easy to add new models and integrators or extend the fmi implementation.

## Quickstart

Let's build your first FMU.

### Prerequisites
- CMake (3.21+)
- C compiler (GCC, Clang, or MSVC)
- uv for testing, and Python >=3.11

The quickest way to build and test a model is via the `csfmu` cli:

```bash
git clone https://github.com/wernertimothy/csfmu.git
cd csfmu
uv sync
uv run csfmu build first_order
uv run csfmu test first_order
```

On Windows, the commands work with CMake's default generator for Visual Studio; csfmu builds its `Release` configuration. Alternatively, run them in a Developer PowerShell for Visual Studio, which provides the MSVC compiler, and select Ninja as CMake generator first, as the main CI job does (Ninja comes with Visual Studio's C++ CMake tools, or install it with `uv tool install ninja`):

```powershell
$env:CMAKE_GENERATOR = "Ninja"
```

To learn more about the cli, go [here][csfmu cli].

To run a model and record its trajectory as CSV, see [simulation][].

### Build Your First FMU (manually)

Alternatively, build with CMake directly.

```bash
git clone https://github.com/wernertimothy/csfmu.git
cd csfmu
cmake -S . -B build -DMODEL=first_order
cmake --build build
```

On Windows, with CMake's default generator for Visual Studio, add `--config Release` to the `cmake --build` call; without it, Visual Studio builds its Debug configuration. Or, in a Developer PowerShell for Visual Studio, add `-G Ninja` to the first `cmake` call.

This creates `first_order.fmu` in the `build/` directory. The FMU is named after the selected model. You can change the output directory with `-DFMU_OUTPUT_DIR=<path>`.

### And Test It (manually)

From the repository root:

```bash
uv sync
uv run pytest
```

### What just Happened?
You've compiled a **first-order lag system** (PT1) into an FMI 2.0 Co-Simulation FMU: one file with the compiled model and its `modelDescription.xml`, which an integration tool that imports FMI 2.0 FMUs can load and couple with other models.

The tests checked it with [FMPy](https://github.com/CATIA-Systems/FMPy): FMPy's validation of the FMU, and every FMI 2.0 Co-Simulation function of the FMU, called the way an integration tool calls them. Where [fmusim](https://github.com/modelica/fmusim) and [VDMCheck2](https://github.com/INTO-CPS-Association/FMI-VDM-Model) are installed, two more tools check it: VDMCheck2 checks the `modelDescription.xml` against a formal model of the standard, fmusim validates the FMU and simulates it with a master of its own. The CI runs both on every model (see [csfmu cli][]).

## Getting Started

Take a look at [getting started][], to learn about the project architecture and what it takes to implement your own model as an FMU.

## Supported Models

Which systems you can turn into an FMU, and which demo model showcases which feature, is described in [supported models][].

## Co-Simulation FMUs

Since you have found your way to this project, you are probably already familiar with what an FMU is.
If not, go here to read more about [Co-Sim FMUs][].

## The Cost of a Step

How much work every step of the simulation takes (evaluations, integration steps, Jacobians, iterations), and how to read it through FMI or in C, is described in [statistics][].

## API Reference

To get an overview over the implemented fmi functions, take a look at the reference for [fmi2][].

## Acknowledgements

This project was a way for me to learn a bit about FMUs and C programming.

A lot of it is inspired by [Modelica's Reference-FMUs](https://github.com/modelica/Reference-FMUs).
Make sure to pay their page a visit, if you haven't done so already.

And although ~~most~~ some of the code was written by a real human being, it was heavily supervised by [Claude Code](https://code.claude.com/docs/en/overview), which accelerated the learning curve regarding both FMU and C code significantly. 

[getting started]: docs/csfmu_gettingStarted.md
[supported models]: docs/csfmu_supportedModels.md
[csfmu cli]: docs/csfmu_cli.md
[simulation]: docs/csfmu_simulation.md
[Co-Sim FMUs]: docs/csfmu_coSimFMUs.md
[statistics]: docs/csfmu_statistics.md
[fmi2]: docs/csfmu_fmi2Reference.md
[fmi3]: docs/csfmu_fmi3Reference.md