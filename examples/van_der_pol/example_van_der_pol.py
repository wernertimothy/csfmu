"""
Example: Simulating the van_der_pol FMU with fmpy

Simulates the van der Pol oscillator for two values of its damping parameter
and shows both as one movie, each over two of its periods:

- Top left, mu = 1, the classic picture: in the phase plane (x1, x2) the runs
  from three starts (the model's (2, 0), one inside and one outside) all end
  on the same closed loop, the limit cycle.
- Top right, x1 over time in periods for mu = 1 and mu = 1000: a smooth
  oscillation turns into a relaxation oscillation.
- Bottom left, mu = 1000 in the Lienard plane (x1, y) with
  y = x1 - x1^3/3 - x2/mu. The slow phases follow the cubic curve
  y = x1 - x1^3/3; at its folds (x1 = +-1) the solution jumps across to the
  other branch.
- Bottom right, for mu = 1000, the step size an explicit method could take:
  2.8 / rho(J), with rho(J) the spectral radius of the Jacobian, about the
  stability limit of RUNGE_KUTTA_4. The FMU integrates with ROS34PW2, whose
  steps are not limited by stability, only by the tolerance and by
  maxStepSize = 1. The green curve is the mean step it took in each
  communication step of 1 s: 1 s over the number of its steps, which the FMU
  logs in its log category logStatistics.

System equations:
    dx1/dt = x2
    dx2/dt = mu*(1 - x1^2)*x2 - x1

Jacobian (the model provides it, .getJacobian):
    J = [[0, 1], [-2*mu*x1*x2 - 1, mu*(1 - x1^2)]]

States: x1 (position), x2 (velocity)
Parameter: mu = 1 (fixed; set to 1000 here before the initialization)
Initial state: x1 = 2, x2 = 0 (set to other starts here for mu = 1)

The periods are 6.6633 for mu = 1 and 1614.40 for mu = 1000 (SciPy's Radau at
rtol = 1e-9). The script measures both, how many steps an explicit method
would need per period, and from the log of the FMU how many steps ROS34PW2
takes in every communication step.

Usage:
    uv run python examples/van_der_pol/example_van_der_pol.py
    uv run python examples/van_der_pol/example_van_der_pol.py --save docs/figures/van_der_pol.gif

--save writes the movie to a file instead of showing it: a .gif needs nothing
else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation

# The FMU (built with: uv run csfmu build van_der_pol), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "van_der_pol.fmu")

# mu = 1: the classic limit cycle
PERIOD_1 = 6.6633  # reference
OUTPUT_INTERVAL_1 = 0.02
STARTS_1 = {  # start values of the states (x1, x2)
    "start (2, 0)": (2.0, 0.0),
    "inside (0.1, 0)": (0.1, 0.0),
    "outside (-3, 3)": (-3.0, 3.0),
}
COLORS_1 = {
    "start (2, 0)": "tab:blue",
    "inside (0.1, 0)": "tab:purple",
    "outside (-3, 3)": "tab:red",
}

# mu = 1000: stiff
MU = 1000.0
PERIOD = 1614.40  # reference
STOP_TIME = 3300.0  # a little more than two periods
OUTPUT_INTERVAL = 1.0  # communication step: maxStepSize of the model
MAX_STEP_SIZE = 1.0

PERIODS_SHOWN = 2
FRAMES = 270
FPS = 20

# RUNGE_KUTTA_4 is stable for h * |lambda| up to about 2.8 (on the negative
# real axis, 2.785; on the imaginary axis, 2.83)
RK4_STABILITY_LIMIT = 2.785

parser = argparse.ArgumentParser(description="Movie of the van der Pol oscillator")
parser.add_argument(
    "--save", metavar="FILE", help="write the movie to FILE (e.g. van_der_pol.gif)"
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(
        f"  {var.name:>4s}  (vr={var.valueReference}, causality={var.causality}, "
        f"variability={var.variability})"
    )


def simulate(
    mu: float, stop_time: float, output_interval: float, start=None, logger=None
):
    """Simulate with the fixed parameter mu (and a start of the states), both
    set before the initialization. With a logger, the FMU logs in all its
    categories, and the logger receives every message."""
    start_values = {"mu": mu}
    if start is not None:
        start_values.update({"x1": start[0], "x2": start[1]})
    result = simulate_fmu(
        fmu_path,
        stop_time=stop_time,
        output_interval=output_interval,
        output=["y1", "y2"],
        start_values=start_values,
        debug_logging=logger is not None,
        logger=logger,
    )
    return result["time"], result["y1"], result["y2"]


# The cost of every communication step, from the log category logStatistics:
# fmi2DoStep logs "Step from a to b: steps=... derivatives=... ...", and
# fmi2Terminate the total and the largest counts of one communication step
statistics_lines: list[str] = []


def keep_statistics(component, instance_name, status, category, message):
    """Logger of the FMU: keeps the messages of the category logStatistics
    (fmpy's logger proxy hands them over formatted, as bytes)."""
    if category == b"logStatistics":
        statistics_lines.append(message.decode("utf-8"))


def counts(line: str) -> dict[str, int]:
    """The counts of a logStatistics line, by name."""
    return {name: int(value) for name, value in re.findall(r"(\w+)=(\d+)", line)}


def spectral_radius(mu: float, x1: np.ndarray, x2: np.ndarray) -> np.ndarray:
    """rho(J) along the trajectory, with the Jacobian of the model."""
    radius = np.empty(len(x1))
    for k, (a, b) in enumerate(zip(x1, x2)):
        jacobian = np.array([[0.0, 1.0], [-2.0 * mu * a * b - 1.0, mu * (1.0 - a * a)]])
        radius[k] = np.max(np.abs(np.linalg.eigvals(jacobian)))
    return radius


def upward_crossings(time: np.ndarray, x1: np.ndarray) -> list[float]:
    """Times at which x1 crosses 0 upward, interpolated linearly."""
    crossings = []
    for k in range(1, len(time)):
        if x1[k - 1] < 0.0 <= x1[k]:
            fraction = x1[k - 1] / (x1[k - 1] - x1[k])
            crossings.append(time[k - 1] + fraction * (time[k] - time[k - 1]))
    return crossings


def explicit_steps_per_period(time, x1, rho) -> float:
    """Steps of 2.8 / rho(J) an explicit method needs over the last full period."""
    crossings = upward_crossings(time, x1)
    within = (time >= crossings[-2]) & (time < crossings[-1])
    return float(np.sum(rho[within] * (time[1] - time[0])) / RK4_STABILITY_LIMIT)


# ── mu = 1: the limit cycle ──────────────────────────────────────────────────

# A long run for the period, the amplitude and the limit cycle itself (its
# last period, drawn faintly)
time_long, x1_long, x2_long = simulate(1.0, 40.0, 0.01)
rho_long = spectral_radius(1.0, x1_long, x2_long)
periods_1 = np.diff(upward_crossings(time_long, x1_long))
on_cycle = time_long > time_long[-1] - PERIOD_1
print(
    f"mu = 1:    period {periods_1[-1]:.4f} (reference {PERIOD_1}), amplitude "
    f"{np.abs(x1_long[on_cycle]).max():.4f}, explicit stability limit at least "
    f"{(RK4_STABILITY_LIMIT / rho_long).min():.2f} s, "
    f"{explicit_steps_per_period(time_long, x1_long, rho_long):.0f} explicit steps per period"
)

# The runs of the movie, from three starts, over two periods
runs_1 = {}
for label, start in STARTS_1.items():
    time_1, run_x1, run_x2 = simulate(
        1.0, PERIODS_SHOWN * PERIOD_1, OUTPUT_INTERVAL_1, start
    )
    runs_1[label] = (run_x1, run_x2)

# ── mu = 1000: stiff ─────────────────────────────────────────────────────────

# The last simulation of the script: fmpy's logger proxy keeps pointing at
# its logger, which would receive the messages of a later FMU too
time, x1, x2 = simulate(MU, STOP_TIME, OUTPUT_INTERVAL, logger=keep_statistics)
lienard_y = x1 - x1**3 / 3.0 - x2 / MU
rho = spectral_radius(MU, x1, x2)
explicit_step = RK4_STABILITY_LIMIT / rho
explicit_steps_so_far = np.cumsum(rho * OUTPUT_INTERVAL) / RK4_STABILITY_LIMIT

periods = np.diff(upward_crossings(time, x1))
print(
    f"mu = 1000: period {periods[-1]:.2f} (reference {PERIOD}), explicit stability "
    f"limit {explicit_step.min():.1e} s to {np.median(explicit_step):.1e} s (median), "
    f"{explicit_steps_per_period(time, x1, rho):.2e} explicit steps per period"
)

# The steps of ROS34PW2 in every communication step, from the log of the FMU
step_lines = [line for line in statistics_lines if line.startswith("Step from")]
assert len(step_lines) == len(time) - 1, "one logStatistics line per fmi2DoStep"
steps = np.array([counts(line)["steps"] for line in step_lines])
evaluations = np.array([counts(line)["derivatives"] for line in step_lines])
mean_step = OUTPUT_INTERVAL / steps  # of communication step k, from time[k]
steps_so_far = np.concatenate([[0], np.cumsum(steps)])  # at each communication point
evaluations_so_far = np.concatenate([[0], np.cumsum(evaluations)])

single = int(np.sum((steps == 1) & (evaluations == 4)))
largest = int(np.argmax(steps))
print(
    f"mu = 1000: {single} of {len(steps)} communication steps are one step of 4 "
    f"evaluations; the first takes {steps[0]} steps, the largest, from "
    f"{time[largest]:.0f} to {time[largest + 1]:.0f} s, {steps[largest]} steps "
    f"and {evaluations[largest]} evaluations, a mean step of "
    f"{mean_step[largest]:.1e} s"
)
for line in statistics_lines[len(step_lines) :]:
    print(f"  fmi2Terminate: {line}")

# Every frame shows both mu at the same fraction of their two periods
fractions = np.linspace(0.0, 1.0, FRAMES)
index_1 = np.minimum(
    np.round(fractions * PERIODS_SHOWN * PERIOD_1 / OUTPUT_INTERVAL_1).astype(int),
    len(time_1) - 1,
)
index = np.minimum(
    np.round(fractions * PERIODS_SHOWN * PERIOD / OUTPUT_INTERVAL).astype(int),
    len(time) - 1,
)

# Over the two periods of the movie: both methods take 4 evaluations per step
# (RUNGE_KUTTA_4, and ROS34PW2 with the Jacobian of the model), so the steps
# compare their cost
end = index[-1]
print(
    f"mu = 1000: over two periods ROS34PW2 takes {steps_so_far[end]} steps and "
    f"{evaluations_so_far[end]} evaluations, an explicit method at least "
    f"{explicit_steps_so_far[end]:.3g} steps, "
    f"{4.0 * explicit_steps_so_far[end] / evaluations_so_far[end]:.0f} times the "
    "evaluations"
)

# ── Animation ────────────────────────────────────────────────────────────────

fig, axes = plt.subplots(2, 2, figsize=(12, 9))
(ax_cycle, ax_x1), (ax_plane, ax_step) = axes

# Top left: mu = 1 in the phase plane, three starts and the limit cycle
ax = ax_cycle
ax.plot(x1_long[on_cycle], x2_long[on_cycle], color="gray", linewidth=4, alpha=0.25)
ax.set_xlim(-3.5, 3.5)
ax.set_ylim(-3.5, 4.0)
ax.set_xlabel("x1")
ax.set_ylabel("x2")
ax.set_title("μ = 1: every start ends on the limit cycle")
ax.grid(True, alpha=0.3)
cycle_trails, cycle_markers = {}, {}
for label in runs_1:
    (cycle_trails[label],) = ax.plot(
        [], [], color=COLORS_1[label], linewidth=1.5, label=label
    )
    (cycle_markers[label],) = ax.plot(
        [], [], "o", color=COLORS_1[label], markeredgecolor="black"
    )
ax.legend(loc="upper right")
cycle_text = ax.text(
    0.03, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)

# Top right: x1 over time, in periods, for both mu
ax = ax_x1
ax.set_xlim(0.0, PERIODS_SHOWN)
ax.set_ylim(-2.5, 2.5)
ax.set_xlabel("t / period")
ax.set_ylabel("x1")
ax.set_title("From an oscillation to a relaxation oscillation")
ax.grid(True, alpha=0.3)
(x1_trail_1,) = ax.plot(
    [], [], color="tab:blue", linewidth=1.5, label=f"μ = 1 (period {PERIOD_1:.2f} s)"
)
(x1_trail,) = ax.plot(
    [],
    [],
    color="tab:green",
    linewidth=1.5,
    label=f"μ = {MU:g} (period {PERIOD:.0f} s)",
)
ax.legend(loc="lower left")

# Bottom left: mu = 1000 in the Lienard plane, with the cubic curve of the slow phases
ax = ax_plane
curve = np.linspace(-2.4, 2.4, 400)
ax.plot(curve, curve - curve**3 / 3.0, "--", color="gray", linewidth=0.8)
ax.plot([-1.0, 1.0], [-2.0 / 3.0, 2.0 / 3.0], "o", color="gray", markersize=4)
ax.set_xlim(-2.4, 2.4)
ax.set_ylim(-1.0, 1.0)
ax.set_xlabel("x1")
ax.set_ylabel("y = x1 - x1³/3 - x2/μ")
ax.set_title(f"μ = {MU:g}: slow along the curve, fast jumps (Liénard plane)")
ax.grid(True, alpha=0.3)
(plane_trail,) = ax.plot([], [], color="tab:green", linewidth=1.5)
(plane_marker,) = ax.plot([], [], "o", color="tab:green", markeredgecolor="black")
plane_text = ax.text(
    0.03, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)

# Bottom right: mu = 1000, the step an explicit method could take, against the
# mean step ROS34PW2 took in each communication step (from logStatistics)
ax = ax_step
ax.set_yscale("log")
ax.set_xlim(0.0, PERIODS_SHOWN * PERIOD)
ax.set_ylim(1e-4, 10.0)
ax.set_xlabel("t [s]")
ax.set_ylabel("step size [s]")
ax.set_title(f"μ = {MU:g}: stiff")
ax.grid(True, which="both", alpha=0.3)
ax.axhline(MAX_STEP_SIZE, color="tab:green", linewidth=0.8, linestyle=":", alpha=0.6)
ax.annotate(
    "ROS34PW2: mean step in each communication step",
    (PERIODS_SHOWN * PERIOD, MAX_STEP_SIZE),
    xytext=(-6, 4),
    textcoords="offset points",
    ha="right",
    va="bottom",
    color="tab:green",
)
ax.annotate(
    "explicit (RK4) stability limit 2.8/ρ(J)",
    (PERIODS_SHOWN * PERIOD, 2e-4),
    xytext=(-6, 0),
    textcoords="offset points",
    ha="right",
    va="center",
    color="tab:orange",
)
(step_trail,) = ax.plot([], [], color="tab:orange", linewidth=1.5)
(mean_step_trail,) = ax.plot(
    [], [], color="tab:green", linewidth=1.5, drawstyle="steps-post"
)
steps_text = ax.text(
    0.02, 0.97, "", transform=ax.transAxes, fontsize=10, va="top", family="monospace"
)

animated = [
    *cycle_trails.values(),
    *cycle_markers.values(),
    cycle_text,
    x1_trail_1,
    x1_trail,
    plane_trail,
    plane_marker,
    plane_text,
    step_trail,
    mean_step_trail,
    steps_text,
]


def init():
    for artist in animated:
        if isinstance(artist, plt.Text):
            artist.set_text("")
        else:
            artist.set_data([], [])
    return animated


def update(frame):
    i1, i = index_1[frame], index[frame]
    for label, (run_x1, run_x2) in runs_1.items():
        cycle_trails[label].set_data(run_x1[: i1 + 1], run_x2[: i1 + 1])
        cycle_markers[label].set_data([run_x1[i1]], [run_x2[i1]])
    cycle_text.set_text(f"t = {time_1[i1]:5.2f} s")

    default_x1, _ = runs_1["start (2, 0)"]
    x1_trail_1.set_data(time_1[: i1 + 1] / PERIOD_1, default_x1[: i1 + 1])
    x1_trail.set_data(time[: i + 1] / PERIOD, x1[: i + 1])

    plane_trail.set_data(x1[: i + 1], lienard_y[: i + 1])
    plane_marker.set_data([x1[i]], [lienard_y[i]])
    plane_text.set_text(f"t = {time[i]:6.0f} s")

    step_trail.set_data(time[: i + 1], explicit_step[: i + 1])
    # the communication steps completed by time[i]; the last point repeats the
    # last value, so that the line ends at time[i]
    mean_step_trail.set_data(
        time[: i + 1] if i else [], np.append(mean_step[:i], mean_step[i - 1 : i])
    )
    steps_text.set_text(
        f"ROS34PW2 steps so far: {steps_so_far[i]:9d}\n"
        f"explicit steps so far: {explicit_steps_so_far[i]:9.3g}"
    )
    return animated


anim = animation.FuncAnimation(
    fig,
    update,
    init_func=init,
    frames=range(FRAMES),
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
