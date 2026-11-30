"""
Example: Simulating the lorenz_attractor FMU with fmpy

Simulates the Lorenz system twice, from starts that differ by 1e-6 in x, and
shows the butterfly effect as a movie:

- Left, both trajectories on the Lorenz attractor, seen along the y-axis onto
  the x-z plane (x to the right, z up): the "butterfly".
- Right, the distance between them on a log scale. It stays near 1e-6 while
  both circle the same wing, and grows in bursts whenever they pass close to
  the origin, where the flow decides which wing comes next: on average
  exponentially, until it is as large as the attractor itself.

System equations:
    dx/dt = sigma*(y - x)
    dy/dt = x*(rho - z) - y
    dz/dt = x*y - beta*z

States: state_x, state_y, state_z; outputs: x, y, z
Default parameters: sigma = 10, rho = 28, beta = 8/3
Default initial state: (1, 1, 1)

The second start is set from here, with fmpy's start_values: the states are
published, so the integration tool can set their start values like any
parameter. Both runs use the tolerance 1e-10, so the numerical error stays far
below the difference of the starts, and the divergence is the model's own.

Usage:
    uv run python examples/lorenz_attractor/example_lorenz_attractor.py
    uv run python examples/lorenz_attractor/example_lorenz_attractor.py --save docs/figures/lorenz_attractor.gif

--save writes the movie to a file instead of showing it: a .gif needs nothing
else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation

# The FMU (built with: uv run csfmu build lorenz_attractor), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "lorenz_attractor.fmu")

STOP_TIME = 30.0
OUTPUT_INTERVAL = 0.01
TOLERANCE = 1e-10
DIFFERENCE = 1e-6  # of the start of state_x
STRIDE = 10  # the movie shows every STRIDE-th communication point
FPS = 20

# Largest Lyapunov exponent of the attractor (sigma = 10, rho = 28, beta = 8/3):
# the average rate at which neighbouring solutions separate
LYAPUNOV_EXPONENT = 0.906

COLORS = {"start (1, 1, 1)": "tab:blue", "x + 1e-6": "tab:orange"}
LINE_WIDTHS = {"start (1, 1, 1)": 1.0, "x + 1e-6": 3.0}
LAYERS = {"start (1, 1, 1)": 3, "x + 1e-6": 2}

parser = argparse.ArgumentParser(description="Movie of the butterfly effect")
parser.add_argument(
    "--save", metavar="FILE", help="write the movie to FILE (e.g. lorenz_attractor.gif)"
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(f"  {var.name:>8s}  (vr={var.valueReference}, causality={var.causality})")

# Simulate both starts; the second one moves the start value of state_x
start_x = next(
    float(var.start)
    for var in model_description.modelVariables
    if var.name == "state_x"
)
starts = {"start (1, 1, 1)": {}, "x + 1e-6": {"state_x": start_x + DIFFERENCE}}
runs = {}
for label, start_values in starts.items():
    result = simulate_fmu(
        fmu_path,
        stop_time=STOP_TIME,
        relative_tolerance=TOLERANCE,
        output_interval=OUTPUT_INTERVAL,
        output=["x", "y", "z"],
        start_values=start_values,
    )
    runs[label] = np.column_stack([result["x"], result["y"], result["z"]])
time = result["time"]

first, second = runs.values()
separation = np.linalg.norm(first - second, axis=1)
separation[0] = DIFFERENCE  # the outputs at t = 0 are rounded to the start

# Growth rate while the separation grows, from when it first exceeds 1e-4 to
# when it first exceeds 1e-1 (still small against the attractor)
growing = (time >= time[np.argmax(separation > 1e-4)]) & (
    time <= time[np.argmax(separation > 1e-1)]
)
rate, offset = np.polyfit(time[growing], np.log(separation[growing]), 1)
for threshold in (1e-3, 1.0):
    crossing = time[np.argmax(separation > threshold)]
    print(f"separation exceeds {threshold:g} at t = {crossing:.2f}")
print(
    f"separation grows like exp({rate:.2f}*t) from 1e-4 to 1e-1 (the long-time "
    f"average, the largest Lyapunov exponent, is {LYAPUNOV_EXPONENT})"
)
print(f"largest separation: {separation.max():.1f}")

# ── Animation ────────────────────────────────────────────────────────────────

fig = plt.figure(figsize=(12, 5.5))
ax_3d = fig.add_subplot(1, 2, 1, projection="3d")
ax_sep = fig.add_subplot(1, 2, 2)

# Left: the attractor in 3D, seen along the y-axis onto the x-z plane (x to the
# right, z up), the classic butterfly; an orthographic projection keeps both
# wings undistorted. The zorder of the runs decides which one is on top
ax = ax_3d
ax.computed_zorder = False
all_points = np.vstack(list(runs.values()))
ax.set_xlim(all_points[:, 0].min(), all_points[:, 0].max())
ax.set_ylim(all_points[:, 1].min(), all_points[:, 1].max())
ax.set_zlim(all_points[:, 2].min(), all_points[:, 2].max())
ax.set_xlabel("x")
ax.set_zlabel("z")
ax.set_yticks([])  # the y-axis points into the picture
ax.set_title("Two starts 1e-6 apart on the Lorenz attractor")
ax.set_proj_type("ortho")
ax.view_init(elev=0.0, azim=-90.0)
# Equal scales on the axes, and the box enlarged to fill the panel (a 3D box
# leaves room around itself for turning the view)
ax.set_box_aspect(np.ptp(all_points, axis=0), zoom=1.35)
trails, markers = {}, {}
for label in runs:
    (trails[label],) = ax.plot(
        [],
        [],
        [],
        color=COLORS[label],
        linewidth=LINE_WIDTHS[label],
        zorder=LAYERS[label],
        label=label,
    )
    (markers[label],) = ax.plot(
        [],
        [],
        [],
        "o",
        color=COLORS[label],
        markeredgecolor="black",
        markersize=7,
        zorder=LAYERS[label] + 2,
    )
# The legend in the empty space between the tops of the wings
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.92), fontsize=8)

# Right: the separation, exponential until it is as large as the attractor
ax = ax_sep
ax.set_yscale("log")
ax.set_xlim(0.0, STOP_TIME)
ax.set_ylim(1e-7, 1e3)
ax.set_xlabel("t")
ax.set_ylabel("distance between the two runs")
ax.set_title("The butterfly effect: the distance grows in bursts")
ax.grid(True, which="both", alpha=0.3)
fitted = time[growing]
ax.plot(
    fitted,
    np.exp(offset + rate * fitted),
    "--",
    color="gray",
    linewidth=1.0,
    label=f"on average exp({rate:.2f}·t)",
)
ax.axhline(DIFFERENCE, color="gray", linewidth=0.8, linestyle=":")
ax.legend(loc="lower right")
(separation_trail,) = ax.plot([], [], color="tab:red", linewidth=1.5)
(separation_marker,) = ax.plot([], [], "o", color="tab:red", markeredgecolor="black")
info_text = ax.text(
    0.02, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)


def update(i):
    for label, run in runs.items():
        trails[label].set_data_3d(run[: i + 1, 0], run[: i + 1, 1], run[: i + 1, 2])
        markers[label].set_data_3d([run[i, 0]], [run[i, 1]], [run[i, 2]])
    separation_trail.set_data(time[: i + 1], separation[: i + 1])
    separation_marker.set_data([time[i]], [separation[i]])
    info_text.set_text(f"t        = {time[i]:5.2f}\ndistance = {separation[i]:.1e}")
    return []


anim = animation.FuncAnimation(
    fig,
    update,
    frames=range(0, len(time), STRIDE),
    interval=1000 / FPS,
    blit=False,
)
fig.tight_layout()

if args.save:
    writer = (
        animation.PillowWriter(fps=FPS) if args.save.lower().endswith(".gif") else None
    )
    anim.save(args.save, writer=writer, dpi=60)
    print(f"Movie written to {args.save}")
else:
    plt.show()
