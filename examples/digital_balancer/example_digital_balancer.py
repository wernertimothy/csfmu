"""
Example: Simulating the digital_balancer FMU with fmpy

Three carts, each balancing an inverted pendulum with the same digital
controller, get the same push. The controller runs inside the FMU at the
sample hits, every 0.02 s: it samples the states, computes the force of the
motor and holds it until it runs again. The integer parameter divider makes
it run only at every divider-th hit: 50 Hz (divider 1), 10 Hz (5) and 5 Hz
(10). The animation shows the carts, the force of each motor as a staircase,
and how the slowest controller loses the pendulum: its safety switch turns
the motor off, and the pendulum falls.

The gains are those of a discrete linear-quadratic regulator designed for
50 Hz. Held for longer, the same force comes too late: the script computes
the closed loop of the linearized model for every divider and finds it
stable up to 8.3 Hz (divider 6).

System equations (Lagrangian mechanics, psi = lean from upright, positive to
the right, b = friction in the pivot):
    x''   = (F + m*l*omega^2*sin(psi) - m*g*sin(psi)*cos(psi) + (b/l)*cos(psi)*omega)
            / (M + m*sin^2(psi))
    psi'' = (g*sin(psi) - cos(psi)*x'' - b*omega/(m*l)) / l

Controller at every divider-th sample hit (discrete states F_c, n, armed):
    if armed and |psi| > psi_max: armed = false   (the safety switch, for good)
    F_c = clamp(K_x*x + K_v*v + K_psi*psi + K_w*omega, -F_max, F_max) if armed, else 0

Default parameters: M = 1 kg, m = 0.1 kg, l = 0.5 m, g = 9.81 m/s^2,
b = 0.05 N.m.s, F_max = 15 N, psi_max = 30 deg, sample time 0.02 s
Input: F_push = 12 N for 0.5 <= t < 0.6 s, else 0

Usage:
    uv run python examples/digital_balancer/example_digital_balancer.py
    uv run python examples/digital_balancer/example_digital_balancer.py --save docs/figures/digital_balancer.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation, patches

# The FMU (built with: uv run csfmu build digital_balancer), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "digital_balancer.fmu")

SAMPLE_TIME = 0.02  # the sample time of the model definition [s]
DIVIDERS = (1, 5, 10)  # the controller runs at every divider-th sample hit
COLORS = ("tab:green", "tab:blue", "tab:red")
# the push: PUSH_FORCE [N] from PUSH_START to PUSH_END [s]
PUSH_FORCE, PUSH_START, PUSH_END = 12.0, 0.5, 0.6
STOP_TIME = 6.0
OUTPUT_INTERVAL = 0.01
STRIDE = 4  # the animation shows every STRIDE-th output point: real time at 25 fps
FPS = 25
FORCE_WINDOW = (0.4, 2.4)  # the force plot shows the push and the reactions to it [s]

parser = argparse.ArgumentParser(description="Animation of the digital_balancer model")
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. digital_balancer.gif)",
)
args = parser.parse_args()

model_description = read_model_description(fmu_path)
start = {
    v.name: v.start for v in model_description.modelVariables if v.start is not None
}
p = {
    name: float(start[name])
    for name in ("M", "m", "l", "g", "K_x", "K_v", "K_psi", "K_w")
}
psi_max = float(start["psi_max"])

# ── Linear stability of the controller at every rate ─────────────────────────
# The model linearized at upright, state (x, v, psi, omega), and the force held
# for divider * SAMPLE_TIME (zero-order hold). The closed loop is stable if all
# eigenvalues of Phi - Gamma*K lie inside the unit circle


def expm(matrix: np.ndarray) -> np.ndarray:
    """Matrix exponential by scaling and squaring of the Taylor series."""
    squarings = max(
        0, int(np.ceil(np.log2(max(np.abs(matrix).sum(axis=1).max(), 1.0)))) + 1
    )
    scaled = matrix / 2**squarings
    result = term = np.eye(len(matrix))
    for k in range(1, 20):
        term = term @ scaled / k
        result = result + term
    for _ in range(squarings):
        result = result @ result
    return result


M, m, l, g = p["M"], p["m"], p["l"], p["g"]
A = np.array(
    [
        [0, 1, 0, 0],
        [0, 0, -m * g / M, 0],
        [0, 0, 0, 1],
        [0, 0, (M + m) * g / (l * M), 0],
    ]
)
B = np.array([0, 1 / M, 0, -1 / (l * M)])
K = np.array([p["K_x"], p["K_v"], p["K_psi"], p["K_w"]])
stable_up_to = None
print("Closed loop of the linearized model (largest |eigenvalue|, stable below 1):")
for divider in range(1, 11):
    augmented = np.zeros((5, 5))
    augmented[:4, :4] = A * SAMPLE_TIME * divider
    augmented[:4, 4] = B * SAMPLE_TIME * divider
    transition = expm(augmented)
    phi, gamma = transition[:4, :4], transition[:4, 4]
    radius = np.abs(np.linalg.eigvals(phi + np.outer(gamma, K))).max()
    print(
        f"  divider {divider:2d} ({1 / (SAMPLE_TIME * divider):5.1f} Hz): {radius:.3f}"
    )
    if radius < 1.0 and (stable_up_to is None or stable_up_to == divider - 1):
        stable_up_to = divider
print(
    f"stable up to divider {stable_up_to} ({1 / (SAMPLE_TIME * stable_up_to):.1f} Hz)"
)

# ── Simulation: the same push at three rates ─────────────────────────────────

# fmpy expects a structured numpy array with 'time' first; a repeated time marks a step
push = np.array(
    [
        (0.0, 0.0),
        (PUSH_START, 0.0),
        (PUSH_START, PUSH_FORCE),
        (PUSH_END, PUSH_FORCE),
        (PUSH_END, 0.0),
        (STOP_TIME, 0.0),
    ],
    dtype=[("time", np.float64), ("F_push", np.float64)],
)

runs = []
for divider in DIVIDERS:
    result = simulate_fmu(
        fmu_path,
        start_values={"divider": divider},
        input=push,
        output=["x", "psi", "F", "armed", "n"],
        stop_time=STOP_TIME,
        output_interval=OUTPUT_INTERVAL,
    )
    runs.append(result)

time = runs[0]["time"]
for divider, result in zip(DIVIDERS, runs):
    rate = 1 / (SAMPLE_TIME * divider)
    psi = np.degrees(result["psi"])
    armed = result["armed"].astype(bool)
    # the force changes in the step from a run of the controller: the times of those runs
    changed = np.nonzero(np.diff(result["F"]))[0]
    runs_at = time[changed]
    line = f"{rate:4.0f} Hz: "
    if armed.all():
        moving = np.nonzero(np.abs(psi) > 0.5)[0]
        line += f"leans at most {np.abs(psi).max():.1f} deg, within 0.5 deg again from {time[moving[-1] + 1]:.2f} s"
    else:
        off = time[np.argmin(armed)]
        line += f"motor off from {off:.2f} s, the pendulum ends at {abs(psi[-1]):.1f} deg (hanging: 180)"
    if len(runs_at) > 1:
        line += f"; the force changes every {np.diff(runs_at).min():.2f} s or more"
    print(line)

# ── Animation ────────────────────────────────────────────────────────────────
# The three carts on rails one above the other, in one view with a fixed
# position axis, so the carts move across it; 5 Hz at the bottom, where its
# pendulum has room to fall

CART_WIDTH, CART_HEIGHT = 0.3, 0.15
LANE_SPACING = 1.25  # distance between the rails [m]
FORCE_SCALE = 0.02  # length of the motor's force arrow [m/N]
PUSH_ARROW = 0.22  # length of the push arrow [m], ending PUSH_GAP before the cart
PUSH_GAP = 0.08

lanes = [-k * LANE_SPACING for k in range(len(DIVIDERS))]  # height of each rail
x_low = (
    min(min(r["x"].min() for r in runs) - l, -CART_WIDTH / 2 - PUSH_GAP - PUSH_ARROW)
    - 0.1
)
x_high = max(r["x"].max() for r in runs) + l + 0.1

fig = plt.figure(figsize=(9.6, 6.0))
grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.15])
ax_cart = fig.add_subplot(grid[:, 0])
ax_angle = fig.add_subplot(grid[0, 1])
ax_force = fig.add_subplot(grid[1, 1])

ax_cart.set_aspect("equal")
ax_cart.set_xlim(x_low, x_high)
ax_cart.set_ylim(lanes[-1] - l - 0.05, CART_HEIGHT / 2 + l + 0.25)
ax_cart.set_yticks([])
ax_cart.set_xlabel("Cart position x [m]")
ax_cart.axvline(0.0, color="gray", linewidth=0.8, alpha=0.4)  # where the carts start

scenes = []
for lane, divider, color in zip(lanes, DIVIDERS, COLORS):
    rate = 1 / (SAMPLE_TIME * divider)
    ax_cart.axhline(y=lane, color="gray", linewidth=1, linestyle="--")  # the rail
    which = "every hit" if divider == 1 else f"every {divider}th hit"
    label = f"{rate:.0f} Hz: controller at {which}"
    title = ax_cart.text(
        x_low + 0.04, lane + CART_HEIGHT / 2 + l + 0.1, label, color=color, fontsize=9
    )
    cart = patches.Rectangle(
        (0, lane),
        CART_WIDTH,
        CART_HEIGHT,
        facecolor=color,
        edgecolor="black",
        linewidth=1.5,
        alpha=0.8,
    )
    ax_cart.add_patch(cart)
    (rod,) = ax_cart.plot([], [], "k-", linewidth=2.5)
    (bob,) = ax_cart.plot([], [], "o", color="black", markersize=7)
    push_arrow = patches.FancyArrow(
        0, 0, 0, 0, width=0.025, head_width=0.07, head_length=0.05, color="tab:orange"
    )
    motor_arrow = patches.FancyArrow(
        0, 0, 0, 0, width=0.025, head_width=0.07, head_length=0.04, color="dimgray"
    )
    ax_cart.add_patch(push_arrow)
    ax_cart.add_patch(motor_arrow)
    scenes.append((lane, cart, rod, bob, push_arrow, motor_arrow, title, label))

ax_angle.set_xlim(0.0, STOP_TIME)
ax_angle.set_ylim(-45.0, 45.0)
ax_angle.set_xlabel("Time [s]")
ax_angle.set_ylabel("Lean of the pendulum [deg]")
ax_angle.grid(True, alpha=0.3)
ax_angle.axvspan(
    PUSH_START, PUSH_END, color="tab:orange", alpha=0.3, label=f"push {PUSH_FORCE:g} N"
)
for limit in (-1, 1):
    ax_angle.axhline(
        limit * np.degrees(psi_max),
        color="gray",
        linestyle="--",
        linewidth=1,
        label="safety limit" if limit > 0 else None,
    )
angle_traces = [ax_angle.plot([], [], color=c, linewidth=1.8)[0] for c in COLORS]
ax_angle.legend(loc="upper right", fontsize=8, frameon=False)

ax_force.set_xlim(*FORCE_WINDOW)
ax_force.set_ylim(-16.0, 16.0)
ax_force.set_xlabel("Time [s]")
ax_force.set_ylabel("Force of the motor [N]")
ax_force.grid(True, alpha=0.3)
ax_force.axvspan(PUSH_START, PUSH_END, color="tab:orange", alpha=0.3)
# a recorded force holds over the step before it (a sample hit at a
# communication point belongs to the next step), hence steps-pre
force_traces = [
    ax_force.plot([], [], color=c, linewidth=1.8, drawstyle="steps-pre")[0]
    for c in COLORS
]

time_text = fig.text(0.01, 0.975, "", ha="left", fontsize=11)
fig.suptitle(
    "Same digital controller, same push, three sample rates", y=0.995, fontsize=12
)

frames = range(0, len(time), STRIDE)


def update(i):
    t = time[i]
    pushing = PUSH_START <= t < PUSH_END
    for scene, result in zip(scenes, runs):
        lane, cart, rod, bob, push_arrow, motor_arrow, title, label = scene
        cx, psi = result["x"][i], result["psi"][i]
        cart.set_xy((cx - CART_WIDTH / 2, lane))
        pivot_y = lane + CART_HEIGHT / 2
        bob_x, bob_y = cx + l * np.sin(psi), pivot_y + l * np.cos(psi)
        rod.set_data([cx, bob_x], [pivot_y, bob_y])
        bob.set_data([bob_x], [bob_y])

        push_arrow.set_data(
            x=cx - CART_WIDTH / 2 - PUSH_GAP - PUSH_ARROW, y=pivot_y, dx=PUSH_ARROW
        )
        push_arrow.set_visible(bool(pushing))

        # the motor's force under the cart, in steps: it only changes when the controller runs
        force = result["F"][i]
        motor_arrow.set_data(x=cx, y=lane - 0.07, dx=FORCE_SCALE * force)
        motor_arrow.set_visible(abs(force) > 0.05)
        # the label turns into the alarm once the safety switch is off
        off = not result["armed"][i]
        rate = label.split(":")[0]
        title.set_text(f"{rate}: safety switch, motor off" if off else label)
        title.set_fontweight("bold" if off else "normal")

    for trace, result in zip(angle_traces, runs):
        trace.set_data(time[: i + 1], np.degrees(result["psi"][: i + 1]))
    for trace, result in zip(force_traces, runs):
        trace.set_data(time[: i + 1], result["F"][: i + 1])
    time_text.set_text(f"t = {t:.2f} s")


anim = animation.FuncAnimation(
    # no blitting: the labels change their text and weight
    fig,
    update,
    frames=frames,
    interval=1000 / FPS,
    blit=False,
)
fig.tight_layout(rect=(0, 0, 1, 0.95))

if args.save:
    writer = (
        animation.PillowWriter(fps=FPS) if args.save.lower().endswith(".gif") else None
    )
    anim.save(args.save, writer=writer, dpi=70)
    print(f"Animation written to {args.save}")
else:
    plt.show()
