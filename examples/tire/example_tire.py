"""
Example: a stiff tire on a real-time bench, closed around a car in Python

The tire FMU (src/models/tire/) is a wheel with its tire: it gets the
velocity of the wheel hub v_x, the load F_z and the drive and brake torques,
integrates the wheel spin and the slip of the tire, and returns the tire
force F_x. Its relaxation lengths are set to 1 mm here, which makes it stiff:
the slip relaxes at |v_x|/sigma, 20000 1/s at 20 m/s, and the tire holds the
wheel at standstill like a spring of 6.4e7 N/m. RUNGE_KUTTA_4 fails on it at a
step of 1 ms; LINEARLY_IMPLICIT_EULER, the integrator of the FMU, takes it in
fixed steps of 1 ms that each cost one evaluation of the state equation and
one 3x3 linear system.

This script is the master of a real-time bench: every 1 ms it sets the car's
speed and the torques, steps the FMU by 1 ms, reads the tire force and moves
the car (a quarter of it, m = F_z/g, on this one wheel) by the same 1 ms. The
car starts at standstill. The driver ramps the drive torque up and lets go at
3 s; the car coasts. From 3.5 s the driver ramps the brake up, past the point
where the tire gives its largest force: the wheel locks and slides. At 5 s
the driver eases off, the wheel spins up again, and the car comes to rest.

The animation shows the slip and the tire force: at the wheel, the speed of
the car against the speed of the tread, and the force at the contact patch;
on the Magic Formula curve, where the tire works; and over time, with the
torques.

Usage:
    uv run python examples/tire/example_tire.py
    uv run python examples/tire/example_tire.py --save docs/figures/tire.gif

--save writes the animation to a file instead of showing it: a .gif needs
nothing else, other formats (e.g. .mp4) need ffmpeg.

Built with an explicit integrator instead (e.g. RUNGE_KUTTA_4), the FMU
cannot take a step of this stiff tire and discards it; the script then says
when, and shows no animation.
"""

import argparse
import math
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from fmpy import extract, read_model_description
from fmpy.fmi1 import FMICallException
from fmpy.fmi2 import FMU2Slave, fmi2Discard
from matplotlib import animation, patches
from matplotlib.collections import LineCollection

# The FMU (built with: uv run csfmu build tire), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "tire.fmu")

SIGMA = 1e-3  # m, both relaxation lengths: the stiff tire
STEP = 1e-3  # s, the frame of the bench: one step of the FMU and of the car
STOP_TIME = 8.5
G = 9.81

# The driver: drive torque up and off, then the brake up past the peak of the
# tire, then eased off
DRIVE_RAMP, DRIVE_TORQUE, DRIVE_OFF = 1.0, 1000.0, 3.0  # s, N*m, s
BRAKE_START, BRAKE_RAMP, BRAKE_TORQUE = 3.5, 1.0, 1500.0  # s, s, N*m
RELEASE_TIME, RELEASE_TORQUE = 5.0, 600.0  # s, N*m


def drive_torque(t: float) -> float:
    return DRIVE_TORQUE * min(1.0, t / DRIVE_RAMP) if t < DRIVE_OFF else 0.0


def brake_torque(t: float) -> float:
    if t < BRAKE_START:
        return 0.0
    if t < RELEASE_TIME:
        return BRAKE_TORQUE * min(1.0, (t - BRAKE_START) / BRAKE_RAMP)
    return RELEASE_TORQUE


STRIDE = 50  # every 50th step is a frame: 0.05 s, real time at 20 frames/s
FPS = 20
TRAIL = 0.6  # s of the trail of the operating point

parser = argparse.ArgumentParser(description="Animation of the tire model")
parser.add_argument(
    "--save", metavar="FILE", help="write the animation to FILE (e.g. tire.gif)"
)
args = parser.parse_args()

# ── The bench: the car closed around the FMU ─────────────────────────────────

model_description = read_model_description(fmu_path)
refs = {v.name: v.valueReference for v in model_description.modelVariables}
start = {
    v.name: float(v.start)
    for v in model_description.modelVariables
    if v.start is not None and v.type == "Real"
}
r, B, C, F_z = start["r"], start["B"], start["C"], start["F_z"]
mu = start["mu0"] + start["mu1"] * (F_z - start["Fz0"]) / start["Fz0"]
D = mu * F_z  # the largest force the tire can give at this load
m = F_z / G  # the quarter of the car that this wheel carries

fmu = FMU2Slave(
    guid=model_description.guid,
    unzipDirectory=extract(fmu_path),
    modelIdentifier=model_description.coSimulation.modelIdentifier,
    instanceName="tire",
)
fmu.instantiate()
fmu.setReal(
    [refs[n] for n in ("sigma_x", "sigma_y", "v_x", "T_drive", "T_brake")],
    [SIGMA, SIGMA, 0.0, drive_torque(0.0), brake_torque(0.0)],
)
fmu.setupExperiment(startTime=0.0)
fmu.enterInitializationMode()
fmu.exitInitializationMode()  # at standstill: the wheel at rest

steps = round(STOP_TIME / STEP)
time = np.arange(steps + 1) * STEP
drive = np.array([drive_torque(t) for t in time])
brake = np.array([brake_torque(t) for t in time])
v, x = np.zeros(steps + 1), np.zeros(steps + 1)
omega, slip, force, deflection = (np.empty(steps + 1) for _ in range(4))
outputs = [refs[n] for n in ("F_x", "slip_x", "omega", "u_x")]
force[0], slip[0], omega[0], deflection[0] = fmu.getReal(outputs)

for n in range(steps):
    # the speed and the torques, held over the frame as a bench holds them
    fmu.setReal(
        [refs["v_x"], refs["T_drive"], refs["T_brake"]], [v[n], drive[n], brake[n]]
    )
    try:
        fmu.doStep(currentCommunicationPoint=time[n], communicationStepSize=STEP)
    except FMICallException as failure:
        if failure.status != fmi2Discard:
            raise
        fmu.freeInstance()
        raise SystemExit(
            f"The FMU discarded the step from t = {time[n]:.3f} s (v = {v[n]:.2f} m/s): "
            f"its integrator cannot take this stiff tire (sigma = {SIGMA} m) in steps of "
            f"{STEP} s. LINEARLY_IMPLICIT_EULER or ROS34PW2_FIXED can, or longer "
            "relaxation lengths make it less stiff."
        ) from None
    force[n + 1], slip[n + 1], omega[n + 1], deflection[n + 1] = fmu.getReal(outputs)
    # the car, by the force at the end of the frame
    x[n + 1] = x[n] + STEP * v[n]
    v[n + 1] = v[n] + STEP * force[n + 1] / m

fmu.terminate()
fmu.freeInstance()

tread = r * omega  # the speed of the tread, against the car's speed v
top = int(np.argmax(v))
driving = time < BRAKE_START
locked = np.flatnonzero((omega < 1.0) & (v > 1.0))
peak = int(np.argmin(np.where(time < time[locked[0]], force, np.inf)))  # on the ramp
spun_up = int(np.flatnonzero((time > RELEASE_TIME) & (slip > -0.2))[0])
stopped = int(np.flatnonzero((time > BRAKE_START) & (np.abs(v) < 1e-3))[0])
print(
    f"driving: largest force {force[driving].max():.0f} N at a slip of {slip[driving].max():.3f}; "
    f"top speed {v[top]:.2f} m/s"
)
print(
    f"braking: largest force {-force[peak]:.0f} N (mu*F_z = {D:.0f} N) at t = {time[peak]:.3f} s, "
    f"slip {slip[peak]:.3f}"
)
print(f"wheel locked from t = {time[locked[0]]:.3f} s to {time[locked[-1]]:.3f} s")
print(f"back on the stable side of the peak at t = {time[spun_up]:.3f} s")
print(
    f"car stopped at t = {time[stopped]:.3f} s after {x[stopped]:.1f} m; "
    f"speed at the end {v[-1]:.1e} m/s"
)

# ── Animation ────────────────────────────────────────────────────────────────
# Above on the left the wheel on the road, seen from the side, the road moving
# past it; on the right the Magic Formula with the tire's operating point.
# Below the speeds, the slip, the forces and the torques over time

V_COLOR, TREAD_COLOR = "tab:blue", "tab:orange"
FORCE_COLOR, DEMAND_COLOR = "tab:red", "0.45"
DRIVE_COLOR, BRAKE_COLOR = "tab:green", "tab:purple"
SPEED_SCALE = 0.03  # m of arrow per m/s
FORCE_SCALE = 0.55 / D  # m of arrow per N: mu*F_z is 0.55 m
PATCH_SCALE = 200  # the deflection of the contact patch, exaggerated
DASH_PERIOD, DASH_LENGTH = 1.2, 0.6  # m, the road markings
SPOKES = 5

fig = plt.figure(figsize=(9.2, 8.8))
outer = fig.add_gridspec(2, 1, height_ratios=[1.15, 1.25], hspace=0.2)
upper = outer[0].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.2)
ax_scene = fig.add_subplot(upper[0])
ax_curve = fig.add_subplot(upper[1])
lower = outer[1].subgridspec(4, 1, hspace=0.12)
ax_speed = fig.add_subplot(lower[0])
ax_slip = fig.add_subplot(lower[1], sharex=ax_speed)
ax_force = fig.add_subplot(lower[2], sharex=ax_speed)
ax_torque = fig.add_subplot(lower[3], sharex=ax_speed)

# the wheel on the road, in metres, its axle at x = 0
ax_scene.set_aspect("equal")
ax_scene.set_xlim(-0.75, 0.75)
ax_scene.set_ylim(-0.24, 0.98)
ax_scene.axis("off")
ax_scene.axhline(0.0, color="0.3", linewidth=2)
dashes = LineCollection([], colors="0.6", linewidths=3)
ax_scene.add_collection(dashes)
tire_disk = patches.Circle((0.0, r), r, facecolor="0.22", edgecolor="black", lw=1.5)
rim = patches.Circle((0.0, r), 0.62 * r, facecolor="0.85", edgecolor="0.4", lw=1.0)
blur = patches.Circle((0.0, r), 0.62 * r, facecolor="0.55", edgecolor="none")
for patch in (tire_disk, rim, blur):
    ax_scene.add_patch(patch)
spokes = [ax_scene.plot([], [], color="0.3", lw=3)[0] for _ in range(SPOKES)]
ax_scene.add_patch(patches.Circle((0.0, r), 0.05 * r, facecolor="0.2", zorder=4))
caliper = patches.FancyBboxPatch(
    (0.12, r - 0.045),
    0.08,
    0.09,
    boxstyle="round,pad=0.005",
    facecolor="white",
    edgecolor="black",
    zorder=5,
)
ax_scene.add_patch(caliper)
ax_scene.text(0.33, r, "brake", color=BRAKE_COLOR, fontsize=8, va="center")
drive_arc = patches.FancyArrowPatch(
    (-0.38 * math.cos(0.45), r + 0.38 * math.sin(0.45)),
    (0.38 * math.cos(0.45), r + 0.38 * math.sin(0.45)),
    connectionstyle="arc3,rad=-0.45",
    arrowstyle="-|>,head_length=6,head_width=4",
    color=DRIVE_COLOR,
    lw=3,
)
ax_scene.add_patch(drive_arc)
drive_label = ax_scene.text(
    -0.36, r + 0.3, "drive", color=DRIVE_COLOR, fontsize=8, ha="right"
)
contact = patches.Rectangle((0.0, -0.025), 0.12, 0.025, facecolor="black", zorder=6)
ax_scene.add_patch(contact)
force_arrow = ax_scene.annotate(
    "",
    xy=(0, 0),
    xytext=(0, 0),
    arrowprops={"arrowstyle": "-|>", "color": FORCE_COLOR, "lw": 3},
)
force_label = ax_scene.text(0, -0.2, "", color=FORCE_COLOR, ha="center", fontsize=9)
speed_arrows = {
    name: ax_scene.annotate(
        "",
        xy=(0, 0),
        xytext=(0, 0),
        arrowprops={"arrowstyle": "-|>", "color": color, "lw": 2.5},
    )
    for name, color in (("v", V_COLOR), ("tread", TREAD_COLOR))
}
ax_scene.text(-0.74, 0.92, "car  v", color=V_COLOR, fontsize=9, va="center")
ax_scene.text(-0.74, 0.83, "tread  r·ω", color=TREAD_COLOR, fontsize=9, va="center")
info = ax_scene.text(
    0.74, 0.96, "", ha="right", va="top", fontsize=9, family="monospace"
)
ax_scene.text(
    0.74,
    -0.21,
    f"contact patch\ndeflection ×{PATCH_SCALE}",
    ha="right",
    fontsize=7,
    color="0.4",
)

# the Magic Formula: the force over the slip, braking on the left, driving on
# the right
kappa = np.linspace(-1.0, 0.3, 800)
ax_curve.plot(
    kappa, np.sin(C * np.arctan(B * np.abs(kappa))) * np.sign(kappa), "k-", lw=1.5
)
peak_slip = math.tan(math.pi / (2 * C)) / B
ax_curve.axvspan(-peak_slip, peak_slip, color="tab:green", alpha=0.08)
for side in (-peak_slip, peak_slip):
    ax_curve.axvline(side, color="0.5", linestyle=":", lw=1)
ax_curve.axhline(0.0, color="0.6", lw=0.8)
ax_curve.text(
    0.0, 1.0, "stable", ha="center", va="center", fontsize=8, color="tab:green"
)
ax_curve.text(0.165, 0.45, "driving", fontsize=8, color=DRIVE_COLOR)
ax_curve.text(
    -0.6,
    -0.5,
    "braking\npast the peak:\nthe wheel locks",
    ha="center",
    fontsize=8,
    color="0.35",
)
ax_curve.set_xlim(-1.02, 0.3)
ax_curve.set_ylim(-1.12, 1.12)
ax_curve.set_xlabel("slip  (r·ω − v)/|v|")
ax_curve.set_ylabel("F_x / (μ·F_z)")
ax_curve.set_title("Magic Formula: where the tire works", fontsize=10)
ax_curve.grid(True, alpha=0.3)
trail = LineCollection([], linewidths=2)
ax_curve.add_collection(trail)
(point,) = ax_curve.plot(
    [], [], "o", color=FORCE_COLOR, markersize=10, markeredgecolor="black"
)
trail_color = np.array(plt.matplotlib.colors.to_rgba(FORCE_COLOR))

# over time
ax_speed.plot(time, v, color=V_COLOR, lw=1.8, label="car v")
ax_speed.plot(time, tread, color=TREAD_COLOR, lw=1.5, label="tread r·ω")
ax_speed.set_ylabel("m/s")
ax_speed.legend(loc="upper right", fontsize=8)
ax_slip.plot(time, slip, color="black", lw=1.5)
for side in (-peak_slip, peak_slip):
    ax_slip.axhline(side, color="0.5", linestyle=":", lw=1)
ax_slip.set_ylabel("slip")
ax_slip.set_ylim(-1.1, 0.25)
ax_force.plot(
    time,
    (drive - brake) / r / 1000,
    color=DEMAND_COLOR,
    lw=1.3,
    linestyle="--",
    label="torques ask  (T_drive − T_brake)/r",
)
ax_force.plot(time, force / 1000, color=FORCE_COLOR, lw=1.8, label="tire gives  F_x")
for limit in (-D, D):
    ax_force.axhline(limit / 1000, color="0.5", linestyle=":", lw=1)
ax_force.set_ylabel("kN")
ax_force.legend(loc="lower left", fontsize=8)
ax_torque.plot(time, drive, color=DRIVE_COLOR, lw=1.8, label="drive T_drive")
ax_torque.plot(time, brake, color=BRAKE_COLOR, lw=1.8, label="brake T_brake")
ax_torque.set_ylabel("N·m")
ax_torque.set_xlabel("time [s]")
ax_torque.legend(loc="upper right", fontsize=8)
cursors = []
for ax in (ax_speed, ax_slip, ax_force, ax_torque):
    ax.grid(True, alpha=0.3)
    ax.set_xlim(0.0, STOP_TIME)
    cursors.append(ax.axvline(0.0, color="black", lw=0.8, alpha=0.5))
for ax in (ax_speed, ax_slip, ax_force):
    ax.tick_params(labelbottom=False)

fig.suptitle(
    "A stiff tire (σ = 1 mm) in fixed 1 ms steps of LINEARLY_IMPLICIT_EULER,"
    " closed around a car in real time",
    fontsize=10.5,
    y=0.99,
)
fig.subplots_adjust(left=0.08, right=0.97, top=0.93, bottom=0.06)

# the wheel turns clockwise as the car drives to the right
angle = -np.concatenate(([0.0], np.cumsum(omega[:-1] * STEP)))
frame_time = STRIDE * STEP


def arrow(annotation, x0: float, y0: float, length: float) -> None:
    annotation.set_position((x0, y0))
    annotation.xy = (x0 + length, y0)
    annotation.set_visible(abs(length) > 1e-3)


def update(i: int):
    # the road moves past the wheel
    offset = -(x[i] % DASH_PERIOD)
    starts = np.arange(-1.8, 1.0, DASH_PERIOD) + offset
    dashes.set_segments([[(s, -0.05), (s + DASH_LENGTH, -0.05)] for s in starts])

    # the wheel: spokes while it turns slowly enough to see them, a blur above
    turn = abs(omega[i]) * frame_time  # rad per frame
    visible = float(np.clip(1.0 - (turn - 0.3) / 0.6, 0.0, 1.0))
    blur.set_alpha(0.9 * (1.0 - visible))
    for k, spoke in enumerate(spokes):
        a = angle[i] + 2 * math.pi * k / SPOKES
        spoke.set_data([0.0, 0.6 * r * math.cos(a)], [r, r + 0.6 * r * math.sin(a)])
        spoke.set_alpha(visible)

    # the torques: the caliper glows with the brake, the arc with the drive
    caliper.set_facecolor(plt.cm.Purples(0.1 + 0.85 * brake[i] / BRAKE_TORQUE))
    drive_arc.set_alpha(drive[i] / DRIVE_TORQUE)
    drive_label.set_alpha(drive[i] / DRIVE_TORQUE)

    # the contact patch, deflected against the rim, and the force on it
    shift = deflection[i] * PATCH_SCALE
    contact.set_x(shift - 0.06)
    arrow(force_arrow, shift, 0.05, force[i] * FORCE_SCALE)
    force_label.set_position((shift + force[i] * FORCE_SCALE / 2, -0.17))
    force_label.set_text(
        f"F_x = {force[i] / 1000:.2f} kN" if abs(force[i]) > 50 else ""
    )

    # the car's speed against the tread's: the slip
    arrow(speed_arrows["v"], -0.4, 0.92, v[i] * SPEED_SCALE)
    arrow(speed_arrows["tread"], -0.4, 0.83, tread[i] * SPEED_SCALE)
    info.set_text(  # rounded first, so that a tiny negative value shows as 0
        f"t = {time[i]:4.2f} s\nv = {round(v[i], 2) + 0.0:5.2f} m/s\n"
        f"slip {round(slip[i], 3) + 0.0:6.3f}"
    )

    # the operating point on the curve, with a short trail through every step
    # (the tire moves along the curve within milliseconds)
    point.set_data([slip[i]], [force[i] / D])
    recent = np.arange(max(0, i - round(TRAIL / STEP)), i + 1)
    pts = np.column_stack([slip[recent], force[recent] / D])
    segments = np.stack([pts[:-1], pts[1:]], axis=1)
    colors = np.tile(trail_color, (len(segments), 1))
    colors[:, 3] = np.linspace(0.0, 0.7, len(segments))
    trail.set_segments(segments)
    trail.set_color(colors)

    for cursor in cursors:
        cursor.set_xdata([time[i], time[i]])


anim = animation.FuncAnimation(
    # no blitting: the trail changes its length and colors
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
    anim.save(args.save, writer=writer, dpi=62)
    print(f"Animation written to {args.save}")
else:
    plt.show()
