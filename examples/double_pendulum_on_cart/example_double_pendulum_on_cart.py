"""
Example: Simulating the double_pendulum_on_cart FMU with fmpy

A double pendulum hangs from a cart that rolls freely on a rail: two point
masses m1, m2 on massless rods l1, l2, the angles theta1, theta2 measured from
hanging down. Released from a large swing (theta1 = theta2 = 2.5 rad) without
a force on the cart, it moves chaotically. The script runs it twice: without
damping, and with viscous friction in both pivots (b1 = b2 = 0.02 N*m*s).

The model writes its equations of motion with a mass matrix, as Lagrange's
equations give them, and leaves the solution for the accelerations to the FMU:

    M(q) * q'' = f(q, q', F),    q = (x, theta1, theta2)

           [ M+m1+m2          (m1+m2)*l1*c1    m2*l2*c2     ]
    M(q) = [ (m1+m2)*l1*c1    (m1+m2)*l1^2     m2*l1*l2*c12 ]
           [ m2*l2*c2         m2*l1*l2*c12     m2*l2^2      ]

with c_i = cos(theta_i), c12 = cos(theta1 - theta2). The friction torques of
the pivots are forces like gravity: they go into the right-hand side f, the
mass matrix stays as it is.

The script checks the solution with the energy and the horizontal momentum,
which it computes from the positions and velocities of the masses, not from
M(q). Without damping both stay constant. With damping the momentum stays
constant (the friction acts between the bodies), and the energy falls by the
work the friction does.

Usage:
    uv run python examples/double_pendulum_on_cart/example_double_pendulum_on_cart.py
    uv run python examples/double_pendulum_on_cart/example_double_pendulum_on_cart.py --save docs/figures/double_pendulum_on_cart.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation, patches
from matplotlib.collections import LineCollection

# The FMU (built with: uv run csfmu build double_pendulum_on_cart), found from this script
fmu_path = str(
    Path(__file__).resolve().parents[2] / "build" / "double_pendulum_on_cart.fmu"
)

START_ANGLES = (2.5, 2.5)  # rad, from hanging down
DAMPING = 0.02  # N*m*s, in both pivots of the damped run
STOP_TIME = 10.0
OUTPUT_INTERVAL = 0.01
STRIDE = 5  # every 5th output is a frame: 0.05 s, real time at 20 frames/s
FPS = 20
TRAIL = 150  # outputs in the trace of the lower mass (1.5 s)

parser = argparse.ArgumentParser(
    description="Animation of the double_pendulum_on_cart model"
)
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. double_pendulum_on_cart.gif)",
)
args = parser.parse_args()

start = {
    v.name: float(v.start)
    for v in read_model_description(fmu_path).modelVariables
    if v.start is not None and v.type == "Real"
}
M, m1, m2, l1, l2, g = (start[name] for name in ("M", "m1", "m2", "l1", "l2", "g"))


def simulate(damping: float) -> dict:
    """One run of the FMU, with the positions of the masses, the energy and the momentum."""
    result = simulate_fmu(
        fmu_path,
        start_values={
            "theta1": START_ANGLES[0],
            "theta2": START_ANGLES[1],
            "b1": damping,
            "b2": damping,
        },
        output=["x", "theta1", "theta2", "v", "omega1", "omega2"],
        stop_time=STOP_TIME,
        output_interval=OUTPUT_INTERVAL,
    )
    x, theta1, theta2 = result["x"], result["theta1"], result["theta2"]
    v, omega1, omega2 = result["v"], result["omega1"], result["omega2"]

    # positions and velocities of the two masses in the plane
    x1, y1 = x + l1 * np.sin(theta1), -l1 * np.cos(theta1)
    x2, y2 = x1 + l2 * np.sin(theta2), y1 - l2 * np.cos(theta2)
    v1x, v1y = v + l1 * np.cos(theta1) * omega1, l1 * np.sin(theta1) * omega1
    v2x, v2y = v1x + l2 * np.cos(theta2) * omega2, v1y + l2 * np.sin(theta2) * omega2

    # energy (potential from hanging down at rest) and momentum
    kinetic = 0.5 * (M * v**2 + m1 * (v1x**2 + v1y**2) + m2 * (v2x**2 + v2y**2))
    potential = g * (m1 * (y1 + l1) + m2 * (y2 + l1 + l2))
    return {
        "time": result["time"],
        "x": x,
        "x1": x1,
        "y1": y1,
        "x2": x2,
        "y2": y2,
        "energy": kinetic + potential,
        "momentum": M * v + m1 * v1x + m2 * v2x,
    }


undamped, damped = simulate(0.0), simulate(DAMPING)
time = undamped["time"]

for name, run in (("undamped", undamped), ("damped", damped)):
    energy, momentum = run["energy"], run["momentum"]
    print(
        f"{name}: energy {energy[0]:.4f} J at the start, {energy[-1]:.4f} J at the end"
    )
    print(
        f"  largest change of the momentum: {np.abs(momentum - momentum[0]).max():.1e} N*s"
    )
print(
    f"undamped: largest change of the energy {np.abs(undamped['energy'] - undamped['energy'][0]).max():.1e} J"
)

# ── Animation ────────────────────────────────────────────────────────────────
# Above the two double pendulums side by side, each with the trace of its
# lower mass, below the energy of both over time

CART_WIDTH, CART_HEIGHT = 0.3, 0.15
COLOR_UNDAMPED, COLOR_DAMPED = "black", "tab:purple"

fig = plt.figure(figsize=(9, 6.6))
grid = fig.add_gridspec(2, 2, height_ratios=[1.2, 1])
ax_left, ax_right = fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1])
ax_energy = fig.add_subplot(grid[1, :])

# one square view for both, which holds every position of the masses and carts
left = min(
    min(r["x2"].min(), r["x1"].min(), r["x"].min() - CART_WIDTH / 2)
    for r in (undamped, damped)
)
right = max(
    max(r["x2"].max(), r["x1"].max(), r["x"].max() + CART_WIDTH / 2)
    for r in (undamped, damped)
)
half = max(l1 + l2, (right - left) / 2) + 0.1
middle = (left + right) / 2


class PendulumView:
    """The cart, the rods, the masses and the fading trace of the lower mass of one run."""

    def __init__(self, ax, run: dict, title: str, color: str):
        self.run = run
        ax.set_aspect("equal")
        ax.set_xlim(middle - half, middle + half)
        ax.set_ylim(-half, half)
        ax.set_xlabel("x [m]")
        ax.set_yticks([])
        ax.axhline(y=0, color="gray", linewidth=1, linestyle="--")  # the rail
        ax.set_title(title, fontsize=10, color=color)
        self.trail = LineCollection([], linewidths=1.5)
        ax.add_collection(self.trail)
        self.cart = patches.Rectangle(
            (0, 0),
            CART_WIDTH,
            CART_HEIGHT,
            facecolor="tab:blue",
            edgecolor="black",
            linewidth=1.5,
        )
        ax.add_patch(self.cart)
        (self.rods,) = ax.plot([], [], "k-", linewidth=2.5)
        (self.masses,) = ax.plot(
            [], [], "o", color="tab:red", markersize=9, markeredgecolor="black"
        )
        self.trail_color = np.array(plt.matplotlib.colors.to_rgba("tab:red"))

    def update(self, i: int):
        r = self.run
        self.cart.set_xy((r["x"][i] - CART_WIDTH / 2, -CART_HEIGHT / 2))
        self.rods.set_data(
            [r["x"][i], r["x1"][i], r["x2"][i]], [0.0, r["y1"][i], r["y2"][i]]
        )
        self.masses.set_data([r["x1"][i], r["x2"][i]], [r["y1"][i], r["y2"][i]])

        # the trace of the lower mass, fading out over TRAIL outputs
        first = max(0, i - TRAIL)
        points = np.column_stack([r["x2"][first : i + 1], r["y2"][first : i + 1]])
        segments = np.stack([points[:-1], points[1:]], axis=1)
        colors = np.tile(self.trail_color, (len(segments), 1))
        colors[:, 3] = np.linspace(0.0, 0.8, len(segments))
        self.trail.set_segments(segments)
        self.trail.set_color(colors)


views = [
    PendulumView(ax_left, undamped, "undamped", COLOR_UNDAMPED),
    PendulumView(
        ax_right, damped, f"damped, b1 = b2 = {DAMPING:g} N·m·s", COLOR_DAMPED
    ),
]
time_text = ax_left.text(0.03, 0.96, "", transform=ax_left.transAxes, va="top")

ax_energy.set_xlim(0.0, STOP_TIME)
ax_energy.set_ylim(-0.5, undamped["energy"].max() * 1.25)
ax_energy.set_xlabel("Time [s]")
ax_energy.set_ylabel("Energy [J]")
ax_energy.grid(True, alpha=0.3)
(line_undamped,) = ax_energy.plot(
    [], [], color=COLOR_UNDAMPED, linewidth=2.0, label="undamped: constant"
)
(line_damped,) = ax_energy.plot(
    [],
    [],
    color=COLOR_DAMPED,
    linewidth=2.0,
    label="damped: taken by the friction",
)
ax_energy.legend(loc="upper right", fontsize=9)
cursor = ax_energy.axvline(0.0, color="black", linewidth=0.8, alpha=0.4)

fig.suptitle("M(q)·q'' = f: the model writes M, the FMU solves for the accelerations")
fig.tight_layout()


def update(i):
    for view in views:
        view.update(i)
    line_undamped.set_data(time[: i + 1], undamped["energy"][: i + 1])
    line_damped.set_data(time[: i + 1], damped["energy"][: i + 1])
    cursor.set_xdata([time[i], time[i]])
    time_text.set_text(f"t = {time[i]:.2f} s")


anim = animation.FuncAnimation(
    # no blitting: the traces change their length and colors
    fig,
    update,
    frames=range(0, len(time), STRIDE),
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
