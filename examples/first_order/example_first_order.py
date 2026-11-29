"""
Example: Simulating the first_order FMU with fmpy

Simulates the first-order lag (PT1) and shows it as a tank: water flows in
with k*u and out through a valve in proportion to the level y, so the level
approaches k*u with the time constant tau. The input is switched on for
0.75 s and then off, so the tank fills and drains again. Next to the tank the
output is traced over time together with the analytic solution.

System equation:
    tau * dx/dt = -x + k*u
    y = x

Default parameters: tau = 0.15 s, k = 1.0
Input: u = 1 for 0 <= t < 0.75 s, then u = 0

Analytic solution (x(0) = 0, switch-off time t1 = 0.75 s):
    y(t) = k * (1 - exp(-t/tau))           for t <= t1
    y(t) = y(t1) * exp(-(t - t1)/tau)      for t > t1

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
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation, patches

# The FMU (built with: uv run csfmu build first_order), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "first_order.fmu")

TAU, K = 0.15, 1.0
SWITCH_OFF = 0.75  # the input drops from 1 to 0 here [s]
STOP_TIME = 1.5
OUTPUT_INTERVAL = 0.01
FPS = 15  # frames per second of the animation (one frame per output point)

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

# Input: 1 until SWITCH_OFF, then 0. fmpy expects a structured numpy array
# with 'time' first; the repeated time marks the step
input_signal = np.array(
    [(0.0, 1.0), (SWITCH_OFF, 1.0), (SWITCH_OFF, 0.0), (STOP_TIME, 0.0)],
    dtype=[("time", np.float64), ("u", np.float64)],
)

result = simulate_fmu(
    fmu_path,
    start_values={"tau": TAU, "k": K},
    input=input_signal,
    output=["u", "y"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, u, y = result["time"], result["u"], result["y"]

# Analytic solution, filling and then draining
y_off = K * (1.0 - np.exp(-SWITCH_OFF / TAU))
y_analytic = np.where(
    time <= SWITCH_OFF,
    K * (1.0 - np.exp(-time / TAU)),
    y_off * np.exp(-(time - SWITCH_OFF) / TAU),
)
print(
    f"largest deviation from the analytic solution: {np.max(np.abs(y - y_analytic)):.1e}"
)

# ── Animation ────────────────────────────────────────────────────────────────

fig, (ax_tank, ax_plot) = plt.subplots(
    1, 2, figsize=(9, 4), gridspec_kw={"width_ratios": [1, 2]}
)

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
inflow = patches.Rectangle((0.18, 0.0), 0.06, 1.4, facecolor="tab:blue", alpha=0.6)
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

animated = [water, inflow, outflow, trace, marker, time_text]


def update(i):
    water.set_height(y[i])
    # the inflow runs while u is on; the outflow stream thickens with the level
    inflow.set_height(1.4 - y[i] if u[i] > 0.0 else 0.0)
    inflow.set_y(y[i])
    outflow.set_width(0.08 * y[i])
    trace.set_data(time[: i + 1], y[: i + 1])
    marker.set_data([time[i]], [y[i]])
    time_text.set_text(f"t = {time[i]:.2f} s")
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
