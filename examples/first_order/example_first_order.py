"""
Example: Simulating the first_order FMU with fmpy

Simulates the first-order lag (PT1) and shows it as a tank: water flows in
with k*u and out through a valve in proportion to the level y, so the level
approaches k*u with the time constant tau. The inflow opens evenly until
0.75 s and closes again until 1.5 s, so the level rises and falls, a little
behind the inflow. Next to the tank the output is traced over time together
with the analytic solution.

At the bottom, two co-simulation masters that exchange values with the FMU
only every 0.15 s. One sets the input at every communication point t_k and
the FMU holds it over the step. The other sets its time derivative, too
(fmi2SetRealInputDerivatives), and the FMU moves the input along it,
u(t_k) + (t - t_k)*du/dt(t_k): the input of the model is the ramp itself,
and the output at the communication points stays on the analytic solution.

System equation:
    tau * dx/dt = -x + k*u
    y = x

Default parameters: tau = 0.15 s, k = 1.0
Input: a triangle, rising from 0 to 1 until t1 = 0.75 s and falling back to
0 until 1.5 s: u = r*t up to t1, then u = r*(2*t1 - t), with r = 1/t1

Analytic solution (x(0) = 0): the triangle is the ramp r*t, minus twice the
ramp that starts at t1, so the output is the response g to the ramp,
    g(s) = k*r*(s - tau + tau*exp(-s/tau))     (g(s) = 0 for s < 0)
    y(t) = g(t) - 2*g(t - t1)

Usage:
    uv run python examples/first_order/example_first_order.py
    uv run python examples/first_order/example_first_order.py --save docs/figures/first_order.gif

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

# The FMU (built with: uv run csfmu build first_order), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "first_order.fmu")

TAU, K = 0.15, 1.0
PEAK = 0.75  # the input rises to 1 until here, then falls back to 0 [s]
STOP_TIME = 1.5
RATE = 1.0 / PEAK  # the slope r of the input [1/s]
OUTPUT_INTERVAL = 0.01
FPS = 15  # frames per second of the animation (one frame per output point)
COMM_STEP = 0.15  # the communication step of the masters at the bottom [s]

parser = argparse.ArgumentParser(description="Animation of the first_order model")
parser.add_argument(
    "--save", metavar="FILE", help="write the animation to FILE (e.g. first_order.gif)"
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(f"  {var.name:>4s}  (vr={var.valueReference}, causality={var.causality})")

# Input: the triangle, linear between its corners. fmpy expects a structured
# numpy array with 'time' first and interpolates linearly between the rows
input_signal = np.array(
    [(0.0, 0.0), (PEAK, 1.0), (STOP_TIME, 0.0)],
    dtype=[("time", np.float64), ("u", np.float64)],
)

result = simulate_fmu(
    fmu_path,
    start_values={"tau": TAU, "k": K},
    input=input_signal,
    output=["y"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, y = result["time"], result["y"]
u = np.interp(time, input_signal["time"], input_signal["u"])


def ramp_response(s):
    """y of the lag for the input r*s from s = 0 on (0 before it)."""
    s = np.maximum(s, 0.0)
    return K * RATE * (s - TAU + TAU * np.exp(-s / TAU))


def analytic_y(t):
    """The triangle is the ramp from 0 minus twice the ramp from PEAK."""
    return ramp_response(t) - 2.0 * ramp_response(t - PEAK)


y_analytic = analytic_y(time)
print(
    f"largest deviation from the analytic solution: {np.max(np.abs(y - y_analytic)):.1e}"
)

# ── Two masters with coarse communication steps ──────────────────────────────

# The same input, exchanged only every COMM_STEP. At every communication point
# t_k both masters set u(t_k); the second one also sets du/dt from t_k on,
# which goes up before the peak and down after it (the peak is a
# communication point). Both read y at the end of every step
refs = {var.name: var.valueReference for var in model_description.modelVariables}
unzip_directory = extract(fmu_path)
steps = round(STOP_TIME / COMM_STEP)
peak_step = round(PEAK / COMM_STEP)
t_k = np.arange(steps + 1) * COMM_STEP
u_k = np.interp(t_k, input_signal["time"], input_signal["u"])
dudt_k = np.where(np.arange(steps + 1) < peak_step, RATE, -RATE)


def run_master(with_derivative: bool) -> np.ndarray:
    """y at the communication points t_k of a master that sets u(t_k), and du/dt with_derivative."""
    fmu = FMU2Slave(
        guid=model_description.guid,
        unzipDirectory=unzip_directory,
        modelIdentifier=model_description.coSimulation.modelIdentifier,
        instanceName="with derivative" if with_derivative else "held",
    )
    fmu.instantiate()
    fmu.setReal([refs["tau"], refs["k"]], [TAU, K])
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()
    fmu.exitInitializationMode()

    y_k = np.empty(steps + 1)
    y_k[0] = fmu.getReal([refs["y"]])[0]
    for k in range(steps):
        fmu.setReal([refs["u"]], [u_k[k]])
        if with_derivative:
            fmu.setRealInputDerivatives([refs["u"]], [1], [dudt_k[k]])
        fmu.doStep(currentCommunicationPoint=t_k[k], communicationStepSize=COMM_STEP)
        y_k[k + 1] = fmu.getReal([refs["y"]])[0]
    fmu.terminate()
    fmu.freeInstance()
    return y_k


y_held_k = run_master(with_derivative=False)
y_moved_k = run_master(with_derivative=True)
error_held = np.abs(y_held_k - analytic_y(t_k))
error_moved = np.abs(y_moved_k - analytic_y(t_k))
print(
    f"master with steps of {COMM_STEP} s, largest error of y at its communication "
    f"points: input held {error_held.max():.3f}, "
    f"with its derivative {error_moved.max():.1e}"
)

# What the model sees as its input over the steps, on the output grid of the
# first run: u(t_k) held, or moved along du/dt(t_k). step_of[i] is the
# communication step k that time[i] lies in
step_of = np.minimum(np.arange(len(time)) // round(COMM_STEP / OUTPUT_INTERVAL), steps)
u_held = u_k[step_of]
u_moved = u_held + (time - t_k[step_of]) * dudt_k[step_of]

# ── Animation ────────────────────────────────────────────────────────────────

fig, axes = plt.subplot_mosaic(
    [["tank", "plot"], ["input", "input"], ["master", "master"]],
    figsize=(9, 9.5),
    gridspec_kw={"width_ratios": [1, 2], "height_ratios": [1.3, 1.0, 1.1]},
)
ax_tank, ax_plot = axes["tank"], axes["plot"]
ax_input, ax_master = axes["input"], axes["master"]

# The tank: walls, water, inflow from the top, outflow through a valve below
ax_tank.set_xlim(-0.3, 1.5)
ax_tank.set_ylim(-0.75, 1.6)
ax_tank.set_aspect("equal")
ax_tank.axis("off")
ax_tank.plot([0.0, 0.0, 1.0, 1.0], [1.25, 0.0, 0.0, 1.25], color="black", linewidth=2)
ax_tank.plot([1.0, 1.35], [0.04, 0.04], color="black", linewidth=1.5)  # outflow pipe
ax_tank.plot([-0.25, 0.25], [1.4, 1.4], color="black", linewidth=1.5)  # inflow pipe
water = patches.Rectangle((0.0, 0.0), 1.0, 0.0, facecolor="tab:blue", alpha=0.6)
ax_tank.add_patch(water)
inflow = patches.Rectangle((0.21, 0.0), 0.0, 1.4, facecolor="tab:blue", alpha=0.6)
ax_tank.add_patch(inflow)
outflow = patches.Rectangle((1.35, -0.4), 0.06, 0.44, facecolor="tab:blue", alpha=0.6)
ax_tank.add_patch(outflow)
ax_tank.text(1.38, -0.45, "outflow ∝ y", ha="center", va="top", fontsize=9)
ax_tank.text(-0.25, 1.45, "inflow k·u", fontsize=9, va="bottom")
ax_tank.text(0.5, -0.12, "level y", ha="center", va="top", fontsize=10)

# The output over time: the analytic solution in full, the simulation traced
ax_plot.set_xlim(0.0, STOP_TIME)
ax_plot.set_ylim(-0.05, 1.15)
ax_plot.set_xlabel("Time [s]")
ax_plot.set_title(f"First-order lag (tau = {TAU} s, k = {K})")
ax_plot.grid(True, alpha=0.3)
ax_plot.plot(time, y_analytic, "--", color="gray", linewidth=1.5, label="analytic y")
ax_plot.plot(
    input_signal["time"],
    input_signal["u"],
    color="tab:orange",
    alpha=0.6,
    label="input u",
)
(trace,) = ax_plot.plot([], [], color="tab:blue", linewidth=2, label="FMU output y")
(marker,) = ax_plot.plot([], [], "o", color="tab:blue")
ax_plot.legend(loc="upper right")
time_text = ax_plot.text(0.02, 0.95, "", transform=ax_plot.transAxes, va="top")

# The input that the model sees with each master
ax_input.set_xlim(0.0, STOP_TIME)
ax_input.set_ylim(-0.05, 1.15)
ax_input.set_ylabel("u in the FMU")
ax_input.grid(True, alpha=0.3)
(held_input,) = ax_input.plot(
    [],
    [],
    color="tab:purple",
    linewidth=1.5,
    drawstyle="steps-post",
    label="held: u(t_k)",
)
(moved_input,) = ax_input.plot(
    [],
    [],
    color="tab:green",
    linewidth=1.5,
    label="with its derivative: u(t_k) + (t - t_k) du/dt(t_k)",
)
(set_points,) = ax_input.plot(
    [], [], "o", color="black", markersize=3, label="set at t_k"
)
ax_input.legend(
    loc="lower center",
    fontsize=8,
    title=f"Two masters that set u every {COMM_STEP} s",
)

# y that each master reads at its communication points
ax_master.set_xlim(0.0, STOP_TIME)
ax_master.set_ylim(ax_plot.get_ylim())
ax_master.set_xlabel("Time [s]")
ax_master.set_ylabel("y read at t_k")
ax_master.grid(True, alpha=0.3)
ax_master.plot(time, y_analytic, "--", color="gray", linewidth=1.5, label="analytic y")
(held_points,) = ax_master.plot(
    [],
    [],
    "o-",
    color="tab:purple",
    markersize=4,
    linewidth=1,
    label=f"input held: up to {error_held.max():.3f} off",
)
(moved_points,) = ax_master.plot(
    [],
    [],
    "o-",
    color="tab:green",
    markersize=4,
    linewidth=1,
    label=f"with its derivative: up to {error_moved.max():.4f} off",
)
ax_master.legend(loc="lower center", fontsize=8)

animated = [
    water,
    inflow,
    outflow,
    trace,
    marker,
    time_text,
    held_input,
    moved_input,
    set_points,
    held_points,
    moved_points,
]


def update(i):
    water.set_height(y[i])
    # the inflow stream is as wide as u; the outflow stream thickens with the level
    inflow.set_width(0.08 * u[i])
    inflow.set_x(0.21 - 0.04 * u[i])
    inflow.set_height(1.4 - y[i])
    inflow.set_y(y[i])
    outflow.set_width(0.08 * y[i])
    trace.set_data(time[: i + 1], y[: i + 1])
    marker.set_data([time[i]], [y[i]])
    time_text.set_text(f"t = {time[i]:.2f} s")
    held_input.set_data(time[: i + 1], u_held[: i + 1])
    moved_input.set_data(time[: i + 1], u_moved[: i + 1])
    exchanged = step_of[i] + 1  # the communication points up to time[i]
    set_points.set_data(t_k[:exchanged], u_k[:exchanged])
    held_points.set_data(t_k[:exchanged], y_held_k[:exchanged])
    moved_points.set_data(t_k[:exchanged], y_moved_k[:exchanged])
    return animated


anim = animation.FuncAnimation(
    fig, update, frames=len(time), interval=1000 / FPS, blit=True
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
