"""
Example: Simulating the bouncing_ball FMU with fmpy

Three balls are dropped from 1 m at the same moment, each with another
coefficient of restitution e: 0.8, 0.7 and 0.5. Every impact is a state
event, which the FMU finds inside its communication steps: the event
indicator z = -h changes its domain when the ball goes below the floor, and
the event update bounces it back with e times its speed. Each flight is e
times shorter than the one before, so the impacts come ever faster; they
would accumulate at a finite time t_inf (Zeno behavior), and the ball comes
to rest instead when it would leave the floor slower than v_min. The
animation shows the balls, their heights and the count of their impacts,
whose steps pile up just before t_inf.

The script compares every impact time the FMU records with the exact one,
and simulates once more with longer communication steps: the impacts are
the same, because the FMU finds them inside the steps.

System equations:
    dh/dt = v
    dv/dt = -g                  (0 and 0 once the ball rests)

State event: z = -h changes from z <= 0 to z > 0 (the ball goes below the floor)
    v+ = -e*v-,  h+ = 0         (bounces, t_impact = t)
    at rest instead if v+ < v_min

Exact impact times (dropped from h0 at rest):
    t_1 = sqrt(2*h0/g),  t_(n+1) = t_n + 2*e^n*v_1/g,  v_1 = sqrt(2*g*h0)
    t_inf = t_1 + 2*v_1*e/(g*(1 - e))

Default parameters: g = 9.81 m/s^2, e = 0.7 (set here for each ball),
v_min = 1e-3 m/s; start h = 1 m, v = 0

Usage:
    uv run python examples/bouncing_ball/example_bouncing_ball.py
    uv run python examples/bouncing_ball/example_bouncing_ball.py --save docs/figures/bouncing_ball.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation

# The FMU (built with: uv run csfmu build bouncing_ball), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "bouncing_ball.fmu")

RESTITUTIONS = (0.8, 0.7, 0.5)  # coefficient of restitution of each ball
COLORS = ("tab:blue", "tab:green", "tab:red")
STOP_TIME = 4.5
OUTPUT_INTERVAL = 0.01  # the communication step
STEPS_COMPARED = (
    0.01,
    0.1,
    STOP_TIME,
)  # communication steps of the comparison (e = 0.7)
STRIDE = 4  # the animation shows every STRIDE-th output point: real time at 25 fps
FPS = 25

parser = argparse.ArgumentParser(description="Animation of the bouncing_ball model")
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. bouncing_ball.gif)",
)
args = parser.parse_args()

model_description = read_model_description(fmu_path)
start = {
    v.name: v.start for v in model_description.modelVariables if v.start is not None
}
g, h0, v_min = float(start["g"]), float(start["h"]), float(start["v_min"])
v1 = math.sqrt(2.0 * g * h0)


def exact_impacts(e: float) -> list[float]:
    """The exact impact times until the ball rests."""
    times = [math.sqrt(2.0 * h0 / g)]
    n = 1
    while e**n * v1 >= v_min:
        times.append(times[-1] + 2.0 * e**n * v1 / g)
        n += 1
    return times


def accumulation_time(e: float) -> float:
    """t_inf: where the impacts would accumulate without v_min."""
    return math.sqrt(2.0 * h0 / g) + 2.0 * v1 * e / (g * (1.0 - e))


def simulate(e: float, output_interval: float) -> dict:
    """Simulate one ball; e is a tunable parameter, set before the initialization."""
    return simulate_fmu(
        fmu_path,
        start_values={"e": e},
        output=["height", "velocity", "bounces", "resting", "t_impact"],
        stop_time=STOP_TIME,
        output_interval=output_interval,
    )


# ── Simulation: three balls ──────────────────────────────────────────────────

runs = [simulate(e, OUTPUT_INTERVAL) for e in RESTITUTIONS]
time = runs[0]["time"]

print("Impacts (state events), from the FMU with communication steps of 0.01 s:")
for e, result in zip(RESTITUTIONS, runs):
    exact = exact_impacts(e)
    bounces = result["bounces"]
    seen = bounces > 0
    errors = np.abs(result["t_impact"][seen] - np.array(exact)[bounces[seen] - 1])
    jumps = np.diff(bounces)
    print(
        f"  e = {e}: {bounces[-1]} impacts (exact {len(exact)}), the last at "
        f"{result['t_impact'][-1]:.6f} s (exact {exact[-1]:.6f} s, t_inf = "
        f"{accumulation_time(e):.4f} s), max |t_impact - t_n| = {errors.max():.1e} s; "
        f"{np.count_nonzero(jumps > 1)} communication steps with more than one impact, "
        f"up to {jumps.max()} in one"
    )

print("Same ball (e = 0.7), other communication steps:")
for step in STEPS_COMPARED:
    result = simulate(0.7, step)
    print(
        f"  step {step:4g} s: {result['bounces'][-1]} impacts, the last at "
        f"{result['t_impact'][-1]:.10f} s, at rest: {bool(result['resting'][-1])}"
    )

# ── Animation ────────────────────────────────────────────────────────────────
# Left the three balls over the floor, right their heights and the count of
# their impacts over time

LANES = (0.0, 1.0, 2.0)  # horizontal position of each ball
BALL_SIZE = 18  # marker size [points]

fig = plt.figure(figsize=(9.6, 6.0))
grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.15])
ax_balls = fig.add_subplot(grid[:, 0])
ax_height = fig.add_subplot(grid[0, 1])
ax_count = fig.add_subplot(grid[1, 1])

ax_balls.set_xlim(-0.6, 2.6)
ax_balls.set_ylim(-0.3, 1.25)
ax_balls.set_xticks([])
ax_balls.set_ylabel("Height [m]")
ax_balls.set_yticks([0.0, 0.25, 0.5, 0.75, 1.0])
ax_balls.axhspan(-0.3, 0.0, color="gray", alpha=0.25)  # the floor
ax_balls.axhline(0.0, color="black", linewidth=1.5)

scenes = []
for lane, e, color in zip(LANES, RESTITUTIONS, COLORS):
    ax_balls.text(
        lane, 1.17, f"e = {e}", color=color, ha="center", fontsize=11, weight="bold"
    )
    (ball,) = ax_balls.plot(
        [], [], "o", color=color, markeredgecolor="black", markersize=BALL_SIZE
    )
    counter = ax_balls.text(lane, -0.09, "", ha="center", va="center", fontsize=9)
    status = ax_balls.text(
        lane, -0.19, "", ha="center", va="center", fontsize=9, weight="bold"
    )
    scenes.append((lane, ball, counter, status))

ax_height.set_xlim(0.0, STOP_TIME)
ax_height.set_ylim(0.0, 1.05)
ax_height.set_xlabel("Time [s]")
ax_height.set_ylabel("Height [m]")
ax_height.grid(True, alpha=0.3)
height_traces = []
for e, color in zip(RESTITUTIONS, COLORS):
    (trace,) = ax_height.plot([], [], color=color, linewidth=1.5, label=f"e = {e}")
    height_traces.append(trace)
    ax_height.axvline(accumulation_time(e), color=color, linestyle="--", linewidth=1)
ax_height.legend(loc="upper right", fontsize=8, frameon=False)

ax_count.set_xlim(0.0, STOP_TIME)
ax_count.set_ylim(0.0, 42.0)
ax_count.set_xlabel("Time [s]")
ax_count.set_ylabel("Impacts so far")
ax_count.grid(True, alpha=0.3)
count_traces = []
for e, color in zip(RESTITUTIONS, COLORS):
    # the count read at a communication point holds until the next one
    (trace,) = ax_count.plot([], [], color=color, linewidth=1.8, drawstyle="steps-post")
    count_traces.append(trace)
    t_inf = accumulation_time(e)
    ax_count.axvline(t_inf, color=color, linestyle="--", linewidth=1)
    ax_count.annotate(
        f"t_inf = {t_inf:.2f} s",
        (t_inf, 41.0),
        xytext=(-4, 0),
        textcoords="offset points",
        ha="right",
        va="top",
        color=color,
        fontsize=8,
        rotation=90,
    )

time_text = fig.text(0.01, 0.975, "", ha="left", fontsize=11)
fig.suptitle(
    "Three balls: the impacts come ever faster until each one rests",
    y=0.995,
    fontsize=12,
)
fig.tight_layout(rect=(0, 0, 1, 0.95))

# The marker is drawn around its center: lift it by its radius, in data
# units, so that the ball lies on the floor at h = 0 (figure and markers are
# both measured in points, so this holds at any dpi)
axes_height_points = ax_balls.get_position().height * fig.get_figheight() * 72.0
y_low, y_high = ax_balls.get_ylim()
radius = (BALL_SIZE / 2.0) / axes_height_points * (y_high - y_low)

frames = range(0, len(time), STRIDE)


def update(i):
    t = time[i]
    for scene, result in zip(scenes, runs):
        lane, ball, counter, status = scene
        ball.set_data([lane], [result["height"][i] + radius])
        counter.set_text(f"{int(result['bounces'][i])} impacts")
        status.set_text("at rest" if result["resting"][i] else "")
    for trace, result in zip(height_traces, runs):
        trace.set_data(time[: i + 1], result["height"][: i + 1])
    for trace, result in zip(count_traces, runs):
        trace.set_data(time[: i + 1], result["bounces"][: i + 1])
    time_text.set_text(f"t = {t:.2f} s")


anim = animation.FuncAnimation(
    # no blitting: the counters change their text
    fig,
    update,
    frames=frames,
    interval=1000 / FPS,
    blit=False,
)

if args.save:
    writer = (
        animation.PillowWriter(fps=FPS) if args.save.lower().endswith(".gif") else None
    )
    anim.save(args.save, writer=writer, dpi=70)
    print(f"Animation written to {args.save}")
else:
    plt.show()
