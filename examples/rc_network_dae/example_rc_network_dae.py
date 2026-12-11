"""
Example: Simulating the rc_network_dae FMU with fmpy

A capacitor C is charged through a network of three resistors. The voltage
v_n of the node where the resistors meet is an algebraic variable: the FMU
solves the current balance at the node for it at every instant. The voltage
v_C across the capacitor is a state.

The source voltage u steps from 0 to 3 V at 1 s and back to 0 V at 6 s. The
node voltage jumps with it, the capacitor voltage follows smoothly. The
script compares both with the exact solution.

Circuit and equations:

    u --R1--+--R2--+
            |      |
           R3      C  v_C
            |      |
           ground ground

    C*dv_C/dt = (v_n - v_C)/R2                       (state v_C)
            0 = (u - v_n)/R1 - (v_n - v_C)/R2 - v_n/R3  (algebraic variable v_n)

Usage:
    uv run python examples/rc_network_dae/example_rc_network_dae.py
    uv run python examples/rc_network_dae/example_rc_network_dae.py --save docs/figures/rc_network_dae.gif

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
from matplotlib.patches import Circle, Rectangle

# The FMU (built with: uv run csfmu build rc_network_dae), found from this script
fmu_path = str(Path(__file__).resolve().parents[2] / "build" / "rc_network_dae.fmu")

# The source voltage: (time from which it holds, value in V)
SOURCE = ((0.0, 0.0), (1.0, 3.0), (6.0, 0.0))
STOP_TIME = 10.0
OUTPUT_INTERVAL = 0.05
FPS = 20

parser = argparse.ArgumentParser(description="Animation of the rc_network_dae model")
parser.add_argument(
    "--save",
    metavar="FILE",
    help="write the animation to FILE (e.g. rc_network_dae.gif)",
)
args = parser.parse_args()

start = {
    v.name: float(v.start)
    for v in read_model_description(fmu_path).modelVariables
    if v.start is not None and v.type == "Real"
}
R1, R2, R3, C = (start[name] for name in ("R1", "R2", "R3", "C"))

# fmpy expects a structured array with 'time' first; a repeated time marks a step
rows = []
for k, (t, value) in enumerate(SOURCE):
    if k > 0:
        rows.append((t, SOURCE[k - 1][1]))
    rows.append((t, value))
rows.append((STOP_TIME, SOURCE[-1][1]))
input_signal = np.array(rows, dtype=[("time", np.float64), ("u", np.float64)])

result = simulate_fmu(
    fmu_path,
    start_values={"u": SOURCE[0][1]},
    input=input_signal,
    output=["u", "v_n", "v_C"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, u, v_n, v_C = result["time"], result["u"], result["v_n"], result["v_C"]

# Exact solution: seen from the capacitor, the source with R1 and R3 is a
# source of u*R3/(R1 + R3) behind R1*R3/(R1 + R3), so v_C relaxes towards that
# voltage with the time constant tau = C*(R2 + R1*R3/(R1 + R3)), and the node
# voltage follows from the current balance
tau = C * (R2 + R1 * R3 / (R1 + R3))


def node_voltage(u, v_C):
    return (u / R1 + v_C / R2) / (1 / R1 + 1 / R2 + 1 / R3)


v_C_exact = np.empty_like(time)
v_C_start, t_start = 0.0, 0.0
for k, t in enumerate(time):
    while len(SOURCE) > 1 and any(t_start < s <= t for s, _ in SOURCE[1:]):
        t_step = min(s for s, _ in SOURCE[1:] if t_start < s <= t)
        held = [value for s, value in SOURCE if s <= t_start][-1]
        target = held * R3 / (R1 + R3)
        v_C_start = target + (v_C_start - target) * math.exp(-(t_step - t_start) / tau)
        t_start = t_step
    held = [value for s, value in SOURCE if s <= t_start][-1]
    target = held * R3 / (R1 + R3)
    v_C_exact[k] = target + (v_C_start - target) * math.exp(-(t - t_start) / tau)
v_n_exact = node_voltage(u, v_C_exact)

print(f"Largest error against the exact solution (tau = {tau:g} s):")
print(f"  v_C: {np.abs(v_C - v_C_exact).max():.1e} V")
print(f"  v_n: {np.abs(v_n - v_n_exact).max():.1e} V")

# ── Animation ────────────────────────────────────────────────────────────────
# Left the circuit with the voltages written at their nodes, right the
# voltages over time

COLOR_U, COLOR_N, COLOR_C = "gray", "tab:blue", "tab:orange"

fig, (ax_circuit, ax) = plt.subplots(
    1, 2, figsize=(10.5, 4.0), gridspec_kw={"width_ratios": [1.2, 1.5]}
)

# the circuit: source at x = 0, node at x = 3, capacitor at x = 6, ground at y = 0
ax_circuit.set_xlim(-3.3, 9.4)
ax_circuit.set_ylim(-0.7, 3.0)
ax_circuit.set_aspect("equal")
ax_circuit.axis("off")
wires = [
    ((0, 0), (0, 0.65)),
    ((0, 1.35), (0, 2)),
    ((0, 2), (1, 2)),
    ((2, 2), (4, 2)),
    ((5, 2), (6, 2)),
    ((3, 2), (3, 1.5)),
    ((3, 0.5), (3, 0)),
    ((6, 2), (6, 1.08)),
    ((6, 0.92), (6, 0)),
    ((0, 0), (6, 0)),
]
for (x0, y0), (x1, y1) in wires:
    ax_circuit.plot([x0, x1], [y0, y1], color="black", linewidth=1.5)
for x, y, w, h, name, dx, dy in (
    (1.5, 2, 1.0, 0.3, "R1", 0, -0.4),
    (4.5, 2, 1.0, 0.3, "R2", 0, -0.4),
    (3, 1, 0.3, 1.0, "R3", -0.5, 0),
):
    ax_circuit.add_patch(
        Rectangle((x - w / 2, y - h / 2), w, h, facecolor="white", edgecolor="black")
    )
    ax_circuit.text(x + dx, y + dy, name, ha="center", va="center", fontsize=9)
for y in (1.08, 0.92):
    ax_circuit.plot([5.55, 6.45], [y, y], color="black", linewidth=2.5)
ax_circuit.text(5.35, 1.0, "C", ha="right", va="center", fontsize=9)
ax_circuit.add_patch(Circle((0, 1), 0.35, facecolor="white", edgecolor="black"))
ax_circuit.text(0, 1.12, "+", ha="center", va="center", fontsize=9)
ax_circuit.text(0, 0.85, "−", ha="center", va="center", fontsize=9)
ax_circuit.plot([3], [2], "o", color=COLOR_N, markersize=7)
label_u = ax_circuit.text(-0.5, 1.0, "", ha="right", va="center", color=COLOR_U)
label_n = ax_circuit.text(3, 2.35, "", ha="center", color=COLOR_N, weight="bold")
label_c = ax_circuit.text(6.6, 1.0, "", va="center", color=COLOR_C, weight="bold")
ax_circuit.text(3, -0.45, "ground", ha="center", fontsize=8, color="gray")

# the voltages over time
ax.set_xlim(0.0, STOP_TIME)
ax.set_ylim(-0.3, max(u) + 0.4)
ax.set_xlabel("Time [s]")
ax.set_ylabel("Voltage [V]")
ax.grid(True, alpha=0.3)
(line_u,) = ax.plot([], [], color=COLOR_U, linewidth=1.5, label="u (input)")
(line_n,) = ax.plot([], [], color=COLOR_N, linewidth=2.0, label="v_n (algebraic)")
(line_c,) = ax.plot([], [], color=COLOR_C, linewidth=2.0, label="v_C (state)")
ax.legend(loc="upper right", fontsize=9)
k_step = round(SOURCE[1][0] / OUTPUT_INTERVAL)
notes = [
    ax.annotate(
        "v_n jumps with u:\nsolved at once",
        (time[k_step + 1], v_n[k_step + 1]),
        xytext=(1.6, 2.2),
        arrowprops={"arrowstyle": "->"},
        fontsize=9,
        color=COLOR_N,
    ),
    ax.annotate(
        "v_C follows:\nintegrated",
        (time[k_step + 30], v_C[k_step + 30]),
        xytext=(3.4, 0.4),
        arrowprops={"arrowstyle": "->"},
        fontsize=9,
        color=COLOR_C,
    ),
]
cursor = ax.axvline(0.0, color="black", linewidth=0.8, alpha=0.4)
fig.suptitle(
    "The node voltage v_n is an algebraic variable, the capacitor voltage v_C a state"
)
fig.tight_layout()


def update(i):
    label_u.set_text(f"u = {u[i]:.1f} V")
    label_n.set_text(f"v_n = {v_n[i]:.2f} V")
    label_c.set_text(f"v_C = {v_C[i]:.2f} V")
    line_u.set_data(time[: i + 1], u[: i + 1])
    line_n.set_data(time[: i + 1], v_n[: i + 1])
    line_c.set_data(time[: i + 1], v_C[: i + 1])
    notes[0].set_visible(i > k_step)
    notes[1].set_visible(i > k_step + 30)
    cursor.set_xdata([time[i], time[i]])


anim = animation.FuncAnimation(
    # no blitting: the labels change their text
    fig,
    update,
    frames=len(time),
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
