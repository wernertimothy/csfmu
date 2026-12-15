"""
Example: Simulating the mass_spring_damper FMU with fmpy

Simulates a mass on a spring and a weak damper that is pulled by a constant
force from rest, and shows it as an animation: the mass swings far past the
point where the spring holds the force, and oscillates around it with slowly
decaying amplitude. Below, its position is traced over time together with the
analytic step response. The animation runs at twice the real speed.

At the bottom, a co-simulation master that exchanges values with the FMU only
every 0.5 s: between its communication points it either holds the position it
read, or extrapolates it with the time derivative the FMU returns
(fmi2GetRealOutputDerivatives): x(t_k) + (t - t_k)*dx/dt(t_k). Below it, the
error of both against the analytic x: between the readings, the extrapolated
position stays closer.

System equation:
    m*x'' + d*x' + k*x = u
    => dx/dt = v
       dv/dt = (-k*x - d*v + u) / m

Parameters: m = 1.0 kg, k = 1.0 N/m, d = 0.2 N.s/m (the model's default is
d = 1.0; this example sets a weaker damper: damping ratio zeta = 0.1)
Input: unit step force (u = 1.0 N)

Analytic solution (x(0) = 0, v(0) = 0), underdamped with
omega_n = sqrt(k/m), zeta = d / (2*sqrt(k*m)), omega_d = omega_n*sqrt(1 - zeta^2):
    x(t) = u/k * (1 - exp(-zeta*omega_n*t) * (cos(omega_d*t) + zeta/sqrt(1 - zeta^2)*sin(omega_d*t)))

Usage:
    uv run python examples/mass_spring_damper/example_mass_spring_damper.py
    uv run python examples/mass_spring_damper/example_mass_spring_damper.py --save docs/figures/mass_spring_damper.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import extract, read_model_description, simulate_fmu
from fmpy.fmi2 import FMU2Slave
from matplotlib import animation, patches
from matplotlib.collections import PolyCollection

# The FMU (built with: uv run csfmu build mass_spring_damper), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "mass_spring_damper.fmu")

M, K, D = 1.0, 1.0, 0.2  # d = 0.2: damping ratio 0.1, a weakly damped spring
FORCE = 1.0  # the step force [N]
STOP_TIME = 30.0  # about five oscillations of 2*pi s each
OUTPUT_INTERVAL = 0.01
STRIDE = 10  # the animation shows every STRIDE-th output point: 0.1 s per frame
FPS = 20  # 20 frames of 0.1 s per second: twice the real speed
COMM_STEP = 0.5  # the communication step of the master [s]

parser = argparse.ArgumentParser(
    description="Animation of the mass_spring_damper model"
)
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. mass_spring_damper.gif)",
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(f"  {var.name:>8s}  (vr={var.valueReference}, causality={var.causality})")

# Step force from t = 0. fmpy expects a structured numpy array with 'time' first
input_signal = np.array(
    [(0.0, FORCE), (STOP_TIME, FORCE)],
    dtype=[("time", np.float64), ("u", np.float64)],
)

result = simulate_fmu(
    fmu_path,
    start_values={"m": M, "k": K, "d": D},
    input=input_signal,
    output=["x", "v"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, x = result["time"], result["x"]

# Analytic step response (underdamped: zeta < 1)
omega_n = np.sqrt(K / M)
zeta = D / (2.0 * np.sqrt(K * M))
omega_d = omega_n * np.sqrt(1.0 - zeta**2)
x_rest = FORCE / K
x_analytic = x_rest * (
    1.0
    - np.exp(-zeta * omega_n * time)
    * (np.cos(omega_d * time) + zeta / np.sqrt(1.0 - zeta**2) * np.sin(omega_d * time))
)
print(
    f"largest deviation from the analytic solution: {np.max(np.abs(x - x_analytic)):.1e}"
)
print(f"overshoot: {x.max() / x_rest - 1.0:.1%} at t = {time[np.argmax(x)]:.2f} s")
# The extrema of the step response are at t_n = n*pi/omega_d, where the mass
# is (u/k)*exp(-zeta*omega_n*t_n) away from its rest position
n = int(STOP_TIME * omega_d / np.pi)
t_n = n * np.pi / omega_d
i_n = int(np.argmin(np.abs(time - t_n)))
print(
    f"extremum {n} at t = {t_n:.2f} s: {abs(x[i_n] - x_rest):.4f} m from rest, "
    f"theory {x_rest * np.exp(-zeta * omega_n * t_n):.4f} m"
)

# ── A master with coarse communication steps ─────────────────────────────────

# The same step response, stepped by a master in steps of COMM_STEP. At every
# communication point it reads x and its time derivative; u = 1 is set before
# the initialization and held, so nothing is set between the steps
refs = {var.name: var.valueReference for var in model_description.modelVariables}
fmu = FMU2Slave(
    guid=model_description.guid,
    unzipDirectory=extract(fmu_path),
    modelIdentifier=model_description.coSimulation.modelIdentifier,
    instanceName="master",
)
fmu.instantiate()
fmu.setReal([refs[name] for name in ("m", "k", "d", "u")], [M, K, D, FORCE])
fmu.setupExperiment(startTime=0.0)
fmu.enterInitializationMode()
fmu.exitInitializationMode()

steps = round(STOP_TIME / COMM_STEP)
x_k, dxdt_k, v_k = np.empty(steps + 1), np.empty(steps + 1), np.empty(steps + 1)
for k in range(steps + 1):
    x_k[k], v_k[k] = fmu.getReal([refs["x"], refs["v"]])
    (dxdt_k[k],) = fmu.getRealOutputDerivatives([refs["x"]], [1])
    if k < steps:
        fmu.doStep(
            currentCommunicationPoint=k * COMM_STEP, communicationStepSize=COMM_STEP
        )
fmu.terminate()
fmu.freeInstance()
print(
    f"largest |dx/dt - v| at the communication points: {np.max(np.abs(dxdt_k - v_k)):.1e}"
)

# What the master has for x between its communication points t_k, on the
# output grid of the first run: x(t_k) held, or extrapolated with dx/dt(t_k).
# step_of[i] is the communication step k that time[i] lies in
step_of = np.arange(len(time)) // round(COMM_STEP / OUTPUT_INTERVAL)
x_held = x_k[step_of]
x_extrapolated = x_held + (time - step_of * COMM_STEP) * dxdt_k[step_of]
error_held = np.abs(x_held - x_analytic)
error_extrapolated = np.abs(x_extrapolated - x_analytic)
print(
    f"master with steps of {COMM_STEP} s, largest error: "
    f"held {error_held.max():.3f} m, extrapolated {error_extrapolated.max():.3f} m; "
    f"mean error: held {error_held.mean():.3f} m, "
    f"extrapolated {error_extrapolated.mean():.3f} m"
)

# ── Animation ────────────────────────────────────────────────────────────────

# The drawing is sized for the largest excursion: the damper's cylinder must
# hold the piston's whole travel, and the mass starts right of the cylinder
TRAVEL = x.max()
CYLINDER = (0.3, 0.5 + TRAVEL)  # from the wall side to the open end
PISTON = 0.4  # where the piston is at x = 0
REST = CYLINDER[1] + 0.3  # where the left face of the mass is at x = 0
BLOCK_WIDTH, BLOCK_HEIGHT = 0.6, 0.8
SPRING_Y, DAMPER_Y = 0.2, -0.2
WIDTH = REST + TRAVEL + BLOCK_WIDTH + 1.0  # room for the mass and the force arrow


def spring(right: float):
    """Zigzag of a spring from the wall to the mass."""
    xs = np.linspace(0.0, right, 26)
    ys = np.full_like(xs, SPRING_Y)
    ys[2:-2] += 0.09 * np.where(np.arange(2, len(xs) - 2) % 2 == 0, 1.0, -1.0)
    return xs, ys


fig, (ax_mass, ax_plot, ax_master, ax_error) = plt.subplots(
    4, 1, figsize=(8, 10.2), gridspec_kw={"height_ratios": [1, 1.3, 1.3, 1.0]}
)

ax_mass.set_xlim(-0.3, WIDTH)
ax_mass.set_ylim(-0.7, 0.8)
ax_mass.set_aspect("equal")
ax_mass.axis("off")
ax_mass.set_title(f"Mass-spring-damper (m = {M} kg, k = {K} N/m, d = {D} N.s/m)")

# Wall and floor
ax_mass.add_patch(patches.Rectangle((-0.2, -0.6), 0.2, 1.2, hatch="////", fill=False))
ax_mass.plot([0.0, WIDTH], [-BLOCK_HEIGHT / 2 - 0.02] * 2, color="gray", linewidth=1)

# Damper: a cylinder on the wall, a piston on the mass
ax_mass.plot([0.0, CYLINDER[0]], [DAMPER_Y, DAMPER_Y], color="black")
ax_mass.plot(
    [CYLINDER[1], CYLINDER[0], CYLINDER[0], CYLINDER[1]],
    [DAMPER_Y + 0.1, DAMPER_Y + 0.1, DAMPER_Y - 0.1, DAMPER_Y - 0.1],
    color="black",
)
(piston,) = ax_mass.plot([], [], color="black", linewidth=1.5)

(spring_line,) = ax_mass.plot([], [], color="tab:gray", linewidth=1.5)
block = patches.Rectangle(
    (REST, -BLOCK_HEIGHT / 2),
    BLOCK_WIDTH,
    BLOCK_HEIGHT,
    facecolor="tab:blue",
    edgecolor="black",
)
ax_mass.add_patch(block)
force_arrow = patches.FancyArrow(
    0.0,
    0.0,
    0.5 * FORCE,
    0.0,
    width=0.06,
    head_width=0.18,
    head_length=0.12,
    color="tab:red",
)
ax_mass.add_patch(force_arrow)
force_text = ax_mass.text(
    0.0, 0.22, f"u = {FORCE:g} N", color="tab:red", fontsize=9, zorder=5
)

ax_plot.set_xlim(0.0, STOP_TIME)
ax_plot.set_ylim(min(x.min(), 0.0) - 0.05, 1.1 * x.max())
ax_plot.set_ylabel("Position x [m]")
ax_plot.grid(True, alpha=0.3)
ax_plot.plot(time, x_analytic, "--", color="gray", linewidth=1.5, label="analytic x")
ax_plot.axhline(
    x_rest, color="tab:orange", linestyle=":", linewidth=1.5, label="rest under u: u/k"
)
(trace,) = ax_plot.plot([], [], color="tab:blue", linewidth=2, label="FMU output x")
(marker,) = ax_plot.plot([], [], "o", color="tab:blue")
ax_plot.legend(loc="lower right")
time_text = ax_plot.text(
    0.98, 0.95, "", transform=ax_plot.transAxes, va="top", ha="right"
)

ax_master.set_xlim(0.0, STOP_TIME)
ax_master.set_ylim(ax_plot.get_ylim())
ax_master.set_ylabel("x at the master [m]")
ax_master.grid(True, alpha=0.3)
ax_master.plot(time, x_analytic, "--", color="gray", linewidth=1.5)
(held_line,) = ax_master.plot(
    [], [], color="tab:purple", linewidth=1.5, label="held: x(t_k)"
)
(extrapolated_line,) = ax_master.plot(
    [],
    [],
    color="tab:green",
    linewidth=1.5,
    label="extrapolated: x(t_k) + (t - t_k) dx/dt(t_k)",
)
(read_points,) = ax_master.plot(
    [], [], "o", color="black", markersize=3, label="read at t_k"
)
ax_master.legend(
    loc="lower right", fontsize=8, title=f"A master that reads x every {COMM_STEP} s"
)

# The error of both against the analytic x: 0 at every reading, growing until
# the next. The areas under the curves are filled, the held one behind
ax_error.set_xlim(0.0, STOP_TIME)
ax_error.set_ylim(0.0, 1.1 * error_held.max())
ax_error.set_xlabel("Time [s]")
ax_error.set_ylabel("error of x [m]")
ax_error.grid(True, alpha=0.3)
held_area = PolyCollection([], facecolor="tab:purple", alpha=0.3, linewidth=0)
extrapolated_area = PolyCollection([], facecolor="tab:green", alpha=0.3, linewidth=0)
ax_error.add_collection(held_area)
ax_error.add_collection(extrapolated_area)
(held_error_line,) = ax_error.plot(
    [],
    [],
    color="tab:purple",
    linewidth=1.5,
    label=f"held: mean {error_held.mean():.3f} m, up to {error_held.max():.3f} m",
)
(extrapolated_error_line,) = ax_error.plot(
    [],
    [],
    color="tab:green",
    linewidth=1.5,
    label=f"extrapolated: mean {error_extrapolated.mean():.3f} m, "
    f"up to {error_extrapolated.max():.3f} m",
)
ax_error.legend(loc="upper right", fontsize=8, title="Error between the readings")


def area(error, i):
    """The area under error[: i + 1]: the curve forward, the zero line back."""
    t = time[: i + 1]
    return [
        np.column_stack(
            (
                np.concatenate((t, t[::-1])),
                np.concatenate((error[: i + 1], np.zeros(i + 1))),
            )
        )
    ]


animated = [
    piston,
    spring_line,
    block,
    force_arrow,
    force_text,
    trace,
    marker,
    time_text,
    held_line,
    extrapolated_line,
    read_points,
    held_area,
    extrapolated_area,
    held_error_line,
    extrapolated_error_line,
]
frames = range(0, len(time), STRIDE)


def update(i):
    left = REST + x[i]
    block.set_x(left)
    spring_line.set_data(*spring(left))
    piston_x = PISTON + x[i]
    piston.set_data(
        [piston_x, piston_x, piston_x, left],
        [DAMPER_Y - 0.08, DAMPER_Y + 0.08, DAMPER_Y, DAMPER_Y],
    )
    right = left + BLOCK_WIDTH
    force_arrow.set_data(x=right, y=0.0)
    force_text.set_position((right + 0.08, 0.22))
    trace.set_data(time[: i + 1], x[: i + 1])
    marker.set_data([time[i]], [x[i]])
    time_text.set_text(f"t = {time[i]:.1f} s")
    held_line.set_data(time[: i + 1], x_held[: i + 1])
    extrapolated_line.set_data(time[: i + 1], x_extrapolated[: i + 1])
    read = step_of[i] + 1  # the communication points up to time[i]
    read_points.set_data(np.arange(read) * COMM_STEP, x_k[:read])
    held_area.set_verts(area(error_held, i))
    extrapolated_area.set_verts(area(error_extrapolated, i))
    held_error_line.set_data(time[: i + 1], error_held[: i + 1])
    extrapolated_error_line.set_data(time[: i + 1], error_extrapolated[: i + 1])
    return animated


anim = animation.FuncAnimation(
    fig, update, frames=frames, interval=1000 / FPS, blit=True
)
fig.tight_layout()

if args.save:
    writer = (
        animation.PillowWriter(fps=FPS) if args.save.lower().endswith(".gif") else None
    )
    anim.save(args.save, writer=writer, dpi=70)
    print(f"Animation written to {args.save}")
else:
    plt.show()
