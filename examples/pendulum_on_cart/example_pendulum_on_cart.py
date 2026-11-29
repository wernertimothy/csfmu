"""
Example: Simulating the pendulum_on_cart FMU with fmpy

Simulates a pendulum that hangs from a cart on a rail. A force pushes the cart
for half a second; the cart rolls on, and the pendulum swings, exchanging
momentum with the cart. Then an equal force in the opposite direction brakes
the cart to a standstill. The animation shows the cart and the pendulum, with
the force as an arrow while it acts, and below it the cart position and the
pendulum angle traced over time. The model's equations are written in C++
(src/models/pendulum_on_cart/equations.cpp).

When to brake: the braking pulse takes back the momentum the push gave, so the
cart stops travelling whenever it comes. But each pulse also sets the pendulum
swinging. Braking one swing period (about 1.45 s) after the push began, the
kick of the brake is in antiphase to the swing the push started and cancels
it: cart and pendulum come almost to rest. Braking at 2.0 s instead, the kick
would come in phase with the swing and throw the pendulum to about 97 degrees.

System equations (Lagrangian mechanics, theta measured from hanging down):
    x_ddot     = (F + m*sin(th)*(l*th_dot^2 + g*cos(th))) / (M + m*sin^2(th))
    th_ddot    = (-F*cos(th) - m*l*th_dot^2*cos(th)*sin(th)
                  - (M+m)*g*sin(th)) / (l*(M + m*sin^2(th)))

States: x (cart position), x_dot (cart velocity),
        theta (pendulum angle from hanging down), theta_dot (angular velocity)

Default parameters: M = 1.0 kg, m = 0.1 kg, l = 0.5 m, g = 9.81 m/s^2
Default initial state: x = 0, x_dot = 0, theta = 0.1 rad, theta_dot = 0
Input: F = 5 N for 0 <= t < 0.5 s (push), F = -5 N for 1.45 <= t < 1.95 s
(brake), else 0

Usage:
    uv run python examples/pendulum_on_cart/example_pendulum_on_cart.py
    uv run python examples/pendulum_on_cart/example_pendulum_on_cart.py --save docs/figures/pendulum_on_cart.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import animation, patches

# The FMU (built with: uv run csfmu build pendulum_on_cart), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "pendulum_on_cart.fmu")

# Model parameters
M = 1.0  # cart mass [kg]
m = 0.1  # pendulum mass [kg]
l = 0.5  # pendulum length [m]
g = 9.81  # gravity [m/s^2]

FORCE, PUSH = 5.0, 0.5  # the cart is pushed with FORCE [N] for PUSH [s] ...
BRAKE = 1.45  # ... and braked with -FORCE for PUSH [s] from here: one swing later
STOP_TIME = 10.0
OUTPUT_INTERVAL = 0.01
STRIDE = 4  # the animation shows every STRIDE-th output point
FPS = 25

parser = argparse.ArgumentParser(description="Animation of the pendulum_on_cart model")
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. pendulum_on_cart.gif)",
)
args = parser.parse_args()

# Read model description to inspect variables
model_description = read_model_description(fmu_path)
print("Model: ", model_description.modelName)
print("Variables:")
for var in model_description.modelVariables:
    print(f"  {var.name:>15s}  (vr={var.valueReference}, causality={var.causality})")

# Input: a short push, then an equal brake. fmpy expects a structured numpy
# array with 'time' first; a repeated time marks a step
input_signal = np.array(
    [
        (0.0, FORCE),
        (PUSH, FORCE),
        (PUSH, 0.0),
        (BRAKE, 0.0),
        (BRAKE, -FORCE),
        (BRAKE + PUSH, -FORCE),
        (BRAKE + PUSH, 0.0),
        (STOP_TIME, 0.0),
    ],
    dtype=[("time", np.float64), ("F", np.float64)],
)


def force_at(t: float) -> float:
    """The force on the cart at time t, as given by the input table."""
    if t < PUSH:
        return FORCE
    if BRAKE <= t < BRAKE + PUSH:
        return -FORCE
    return 0.0


result = simulate_fmu(
    fmu_path,
    start_values={"M": M, "m": m, "l": l, "g": g},
    input=input_signal,
    output=["x", "theta", "state_x_dot", "state_theta", "state_theta_dot"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, x, theta = result["time"], result["x"], result["theta"]

# Between the forces no horizontal force acts, so the horizontal momentum of
# cart and pendulum together, p = (M+m)*x_dot + m*l*cos(theta)*theta_dot, stays
# constant: the impulse F * PUSH of the push, and 0 after the brake took it back
momentum = (M + m) * result["state_x_dot"] + m * l * np.cos(
    result["state_theta"]
) * result["state_theta_dot"]
rolling = (time >= PUSH) & (time <= BRAKE)
stopped = time >= BRAKE + PUSH
print(
    f"momentum between push and brake: {momentum[rolling].min():.6f} ... "
    f"{momentum[rolling].max():.6f} N.s (impulse F*t = {FORCE * PUSH:g} N.s)"
)
print(
    f"momentum after the brake: {momentum[stopped].min():.1e} ... "
    f"{momentum[stopped].max():.1e} N.s"
)
print(
    f"after the brake the cart stays between {x[stopped].min():.3f} and "
    f"{x[stopped].max():.3f} m, the pendulum within "
    f"{np.degrees(np.abs(theta[stopped]).max()):.1f} deg"
)
print(
    f"largest pendulum angle before the brake: "
    f"{np.degrees(np.abs(theta[time < BRAKE]).max()):.1f} deg"
)

# ── Animation ────────────────────────────────────────────────────────────────

CART_WIDTH, CART_HEIGHT = 0.3, 0.15
bob_x = x + l * np.sin(theta)
bob_y = -l * np.cos(theta)

fig, (ax_cart, ax_plot) = plt.subplots(
    2, 1, figsize=(8, 5.5), gridspec_kw={"height_ratios": [1, 1.1]}
)

ax_cart.set_aspect("equal")
# The cart rolls far after the push, so the view follows it: VIEW metres wide,
# the axis labels show where on the rail it is
VIEW = 3.0
ax_cart.set_ylim(-l - 0.15, CART_HEIGHT + 0.2)
ax_cart.set_xlabel("x [m]")
ax_cart.set_title(f"Pendulum on a cart (M = {M} kg, m = {m} kg, l = {l} m)")
ax_cart.axhline(y=0, color="gray", linewidth=1, linestyle="--")  # the rail
ax_cart.set_yticks([])

cart = patches.Rectangle(
    (0, 0),
    CART_WIDTH,
    CART_HEIGHT,
    facecolor="tab:blue",
    edgecolor="black",
    linewidth=1.5,
)
ax_cart.add_patch(cart)
(rod,) = ax_cart.plot([], [], "k-", linewidth=2.5)
(bob,) = ax_cart.plot(
    [], [], "o", color="tab:red", markersize=10, markeredgecolor="black"
)
force_arrow = patches.FancyArrow(
    0.0,
    0.0,
    0.0,
    0.0,
    width=0.03,
    head_width=0.08,
    head_length=0.06,
    color="tab:orange",
)
ax_cart.add_patch(force_arrow)
force_text = ax_cart.text(0.0, 0.0, "", color="tab:orange", fontsize=9, ha="right")

ax_plot.set_xlim(0.0, STOP_TIME)
ax_plot.set_ylim(min(x.min(), 0.0) - 0.1, x.max() + 0.1)
ax_plot.set_xlabel("Time [s]")
ax_plot.set_ylabel("Cart position x [m]", color="tab:blue")
ax_plot.grid(True, alpha=0.3)
ax_plot.axvspan(
    0.0, PUSH, color="tab:orange", alpha=0.15, label=f"push F = {FORCE:g} N"
)
ax_plot.axvspan(
    BRAKE,
    BRAKE + PUSH,
    color="tab:purple",
    alpha=0.15,
    label=f"brake F = {-FORCE:g} N",
)
(x_trace,) = ax_plot.plot([], [], color="tab:blue", linewidth=2, label="cart x")
ax_angle = ax_plot.twinx()
ax_angle.set_ylim(np.degrees(np.abs(theta).max()) * np.array([-1.15, 1.15]))
ax_angle.set_ylabel("Pendulum angle [deg]", color="tab:red")
(theta_trace,) = ax_angle.plot(
    [], [], color="tab:red", linewidth=1.5, label="pendulum angle"
)
ax_plot.legend(
    handles=[x_trace, theta_trace, *ax_plot.patches],
    loc="lower center",
    bbox_to_anchor=(0.5, 1.0),
    ncol=4,
    frameon=False,
    fontsize=9,
)
time_text = ax_cart.text(0.02, 0.92, "", transform=ax_cart.transAxes, va="top")

animated = [cart, rod, bob, force_arrow, force_text, x_trace, theta_trace, time_text]
frames = range(0, len(time), STRIDE)


def update(i):
    cx = x[i]
    ax_cart.set_xlim(cx - VIEW / 2, cx + VIEW / 2)
    cart.set_xy((cx - CART_WIDTH / 2, 0))
    rod.set_data([cx, bob_x[i]], [CART_HEIGHT / 2, bob_y[i]])
    bob.set_data([bob_x[i]], [bob_y[i]])

    # the force as an arrow onto the cart, while it acts: the push from the
    # left, the brake from the right
    force = force_at(time[i])
    if force > 0.0:
        start, length, side = cx - CART_WIDTH / 2 - 0.3, 0.22, "right"
        color, offset = "tab:orange", -0.02
    else:
        start, length, side = cx + CART_WIDTH / 2 + 0.3, -0.22, "left"
        color, offset = "tab:purple", 0.02
    force_arrow.set_data(x=start, y=CART_HEIGHT / 2, dx=length)
    force_arrow.set_color(color)
    force_arrow.set_visible(force != 0.0)
    force_text.set_text(f"F = {force:g} N" if force != 0.0 else "")
    force_text.set_color(color)
    force_text.set_horizontalalignment(side)
    force_text.set_position((start + offset, CART_HEIGHT / 2))

    x_trace.set_data(time[: i + 1], x[: i + 1])
    theta_trace.set_data(time[: i + 1], np.degrees(theta[: i + 1]))
    time_text.set_text(f"t = {time[i]:.2f} s")
    return animated


anim = animation.FuncAnimation(
    # no blitting: the view moves with the cart, so the axes are redrawn
    fig,
    update,
    frames=frames,
    interval=1000 / FPS,
    blit=False,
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
