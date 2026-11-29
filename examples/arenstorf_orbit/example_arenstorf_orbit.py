"""
Example: Simulating the arenstorf_orbit FMU with fmpy

Simulates the Arenstorf orbit, a satellite in the restricted three-body problem
of earth and moon, and shows it as a movie in two views:

- Left, the coordinates of the model, which rotate with earth and moon, so both
  stay in place: the earth at (-mu, 0), the moon at (1 - mu, 0). The units are
  chosen so that earth and moon turn once around their center of mass in 2*pi.
- Right, the same motion seen from outside, in coordinates that do not rotate:
      X = x*cos(t) - y*sin(t),   Y = x*sin(t) + y*cos(t)
  There the moon circles the earth (both around their center of mass at the
  origin), and the satellite flies between them.

System equations:
    D1  = ((x + mu)^2 + y^2)^(3/2)
    D2  = ((x - mu')^2 + y^2)^(3/2),   mu' = 1 - mu
    x'' = x + 2*y' - mu'*(x + mu)/D1 - mu*(x - mu')/D2
    y'' = y - 2*x' - mu'*y/D1 - mu*y/D2

States: x, y (position), vx, vy (velocity)
Default parameter: mu = 0.012277471
Default initial state: x = 0.994, y = 0, vx = 0, vy = -2.0015851063790825

From its start the satellite is back after the period T = 17.0652... It
starts, and returns every period, close to the moon, where it is fast, and is
slow far out. The FMU
integrates with DORMAND_PRINCE_5, whose step size follows the tolerance of the
experiment. The orbit is sensitive to errors, so the movie shows two
satellites from the same start over three periods: one simulated with
tolerance 1e-9 (blue), which stays on the orbit, and one with tolerance 1e-6
(orange, drawn wider underneath), which follows it for two periods and leaves
it in the third.

The orbit is periodic only relative to earth and moon: in one period T they
turn T / (2*pi) = 2.72 times, so seen from outside the satellite does not
return to where it started.

Usage:
    uv run python examples/arenstorf_orbit/example_arenstorf_orbit.py
    uv run python examples/arenstorf_orbit/example_arenstorf_orbit.py --save docs/figures/arenstorf_orbit.gif

--save writes the movie to a file instead of showing it: a .gif needs nothing
else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation

# The FMU (built with: uv run csfmu build arenstorf_orbit), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "arenstorf_orbit.fmu")

PERIOD = 17.0652165601579625588917206249
PERIODS = 3
OUTPUTS_PER_PERIOD = 400  # communication points per period
STRIDE = 6  # the movie shows every STRIDE-th of them
FPS = 20
TOLERANCES = {"tolerance 1e-9": 1e-9, "tolerance 1e-6": 1e-6}
COLORS = {"tolerance 1e-9": "tab:blue", "tolerance 1e-6": "tab:orange"}

# The loose run is drawn wider and underneath, so it shows as an orange edge
# around the blue one as long as both follow the same orbit
LINE_WIDTHS = {"tolerance 1e-9": 1.5, "tolerance 1e-6": 4.0}
MARKER_SIZES = {"tolerance 1e-9": 7, "tolerance 1e-6": 12}
LAYERS = {"tolerance 1e-9": 3, "tolerance 1e-6": 2}

parser = argparse.ArgumentParser(description="Movie of the Arenstorf orbit")
parser.add_argument(
    "--save", metavar="FILE", help="write the movie to FILE (e.g. arenstorf_orbit.gif)"
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(f"  {var.name:>8s}  (vr={var.valueReference}, causality={var.causality})")

mu = next(
    float(var.start) for var in model_description.modelVariables if var.name == "mu"
)
start = np.array(
    [
        float(var.start)
        for name in ("x", "y", "vx", "vy")
        for var in model_description.modelVariables
        if var.name == name
    ]
)

# Simulate both tolerances; the frames of the movie are communication points
runs = {}
for label, tolerance in TOLERANCES.items():
    result = simulate_fmu(
        fmu_path,
        stop_time=PERIODS * PERIOD,
        relative_tolerance=tolerance,
        output=["x", "y", "vx", "vy"],
        output_interval=PERIOD / OUTPUTS_PER_PERIOD,
    )
    # a dict of arrays, so that the inertial coordinates can be added below
    runs[label] = {name: result[name] for name in result.dtype.names}

    # Distance of the state (position and velocity) from the start after each period
    state = np.column_stack([result[name] for name in ("x", "y", "vx", "vy")])
    for k in range(1, PERIODS + 1):
        i = int(np.argmin(np.abs(result["time"] - k * PERIOD)))
        distance = np.linalg.norm(state[i] - start)
        print(f"{label}: distance from the start after {k} period(s): {distance:.3e}")

time = runs["tolerance 1e-9"]["time"]

# The same motion seen from outside: the model's coordinates turn
# counterclockwise by the angle t (the Coriolis terms +2*y' and -2*x' of the
# equations belong to that direction), so they are turned back by t
cos_t, sin_t = np.cos(time), np.sin(time)
for run in runs.values():
    run_x, run_y = run["x"], run["y"]
    run_inertial = (run_x * cos_t - run_y * sin_t, run_x * sin_t + run_y * cos_t)
    run["X"], run["Y"] = run_inertial
earth = (-mu * cos_t, -mu * sin_t)
moon = ((1.0 - mu) * cos_t, (1.0 - mu) * sin_t)

# ── Animation ────────────────────────────────────────────────────────────────

fig, (ax_rotating, ax_inertial) = plt.subplots(1, 2, figsize=(11, 5))
margin = 0.15


def add_satellites(ax):
    """Trails and markers of both runs in one panel."""
    trails, markers = {}, {}
    for label in runs:
        (trails[label],) = ax.plot(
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
            "o",
            color=COLORS[label],
            markersize=MARKER_SIZES[label],
            markeredgecolor="black",
            zorder=LAYERS[label] + 2,
        )
    return trails, markers


# Left: rotating with earth and moon, which stay in place
ax = ax_rotating
ax.set_aspect("equal")
all_x = np.concatenate([run["x"] for run in runs.values()])
all_y = np.concatenate([run["y"] for run in runs.values()])
ax.set_xlim(all_x.min() - margin, all_x.max() + margin)
ax.set_ylim(all_y.min() - margin, all_y.max() + margin)
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_title("Rotating with earth and moon (the model)")
ax.grid(True, alpha=0.3)

ax.plot(-mu, 0.0, "o", color="tab:green", markersize=14, markeredgecolor="black")
ax.annotate(
    "Earth", (-mu, 0.0), xytext=(0, -22), textcoords="offset points", ha="center"
)
ax.plot(1.0 - mu, 0.0, "o", color="silver", markersize=7, markeredgecolor="black")
ax.annotate(
    "Moon", (1.0 - mu, 0.0), xytext=(0, -18), textcoords="offset points", ha="center"
)

# The first period of the accurate run as a faint reference
first = time <= PERIOD
reference = runs["tolerance 1e-9"]
ax.plot(
    reference["x"][first],
    reference["y"][first],
    "--",
    color="gray",
    linewidth=0.8,
    alpha=0.5,
)

rotating_trails, rotating_markers = add_satellites(ax)
ax.legend(loc="upper right")
info_text = ax.text(
    0.02, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)

# Right: seen from outside, the moon orbits the earth
ax = ax_inertial
ax.set_aspect("equal")
radius = max(np.hypot(run["X"], run["Y"]).max() for run in runs.values()) + margin
ax.set_xlim(-radius, radius)
ax.set_ylim(-radius, radius)
ax.set_xlabel("X")
ax.set_ylabel("Y")
ax.set_title("Seen from outside (the moon orbits)")
ax.grid(True, alpha=0.3)

# Path of the moon around the center of mass
angle = np.linspace(0.0, 2.0 * np.pi, 361)
ax.plot(
    (1.0 - mu) * np.cos(angle),
    (1.0 - mu) * np.sin(angle),
    ":",
    color="gray",
    linewidth=0.8,
)
(earth_marker,) = ax.plot(
    [],
    [],
    "o",
    color="tab:green",
    markersize=14,
    markeredgecolor="black",
    label="Earth",
)
(moon_marker,) = ax.plot(
    [], [], "o", color="silver", markersize=7, markeredgecolor="black", label="Moon"
)

inertial_trails, inertial_markers = add_satellites(ax)
ax.legend(handles=[earth_marker, moon_marker], loc="upper right")
moon_text = ax.text(
    0.02, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)

animated = [
    *rotating_trails.values(),
    *rotating_markers.values(),
    info_text,
    *inertial_trails.values(),
    *inertial_markers.values(),
    earth_marker,
    moon_marker,
    moon_text,
]


def init():
    for artist in animated:
        if isinstance(artist, plt.Text):
            artist.set_text("")
        else:
            artist.set_data([], [])
    return animated


def update(i):
    for label, run in runs.items():
        rotating_trails[label].set_data(run["x"][: i + 1], run["y"][: i + 1])
        rotating_markers[label].set_data([run["x"][i]], [run["y"][i]])
        inertial_trails[label].set_data(run["X"][: i + 1], run["Y"][: i + 1])
        inertial_markers[label].set_data([run["X"][i]], [run["Y"][i]])
    earth_marker.set_data([earth[0][i]], [earth[1][i]])
    moon_marker.set_data([moon[0][i]], [moon[1][i]])

    accurate, loose = runs["tolerance 1e-9"], runs["tolerance 1e-6"]
    speed = np.hypot(accurate["vx"][i], accurate["vy"][i])
    apart = np.hypot(accurate["x"][i] - loose["x"][i], accurate["y"][i] - loose["y"][i])
    info_text.set_text(
        f"t = {time[i] / PERIOD:5.3f} T\nspeed  = {speed:6.3f}\napart  = {apart:.1e}"
    )
    moon_text.set_text(f"moon orbits = {time[i] / (2.0 * np.pi):5.3f}")
    return animated


anim = animation.FuncAnimation(
    fig,
    update,
    init_func=init,
    frames=range(0, len(time), STRIDE),
    interval=1000 / FPS,
    blit=True,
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
