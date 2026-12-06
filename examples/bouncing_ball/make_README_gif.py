"""
Header animation of the repository README: the bouncing_ball FMU

One ball, dropped from 1 m, bounces with e = 0.7 until it rests: its height
over time, the time running from left to right. Nothing but the ball, the
dashed trace of its path and the ground is drawn, on a transparent
background, in GitHub grays (Primer) that read on GitHub's light and dark
background: the ball and the ground in #6e7781, the trace a step lighter in
#848d97 (contrast on #ffffff and #0d1117: 4.55 and 4.16, and 3.37 and 5.62).
The animation starts with the drop. After the ball comes to rest at the
right edge, the time runs on, so the ball moves along the ground out of the
picture. The first frame without the ball is held for a second, so that the
whole dashed trace can be seen, then the animation starts again.

The result is an animated PNG (APNG), not a GIF: its alpha channel lets the
smooth edges of the ball blend into either background, where a GIF, which
knows only fully transparent or opaque pixels, would leave a halo.

The trajectory comes from the FMU itself, in frames of 20 ms (50 fps). At
50 fps the ball falls up to 9 cm between two frames before an impact, so
the frame nearest to every impact shows the ball at the impact time the FMU
records, on the ground (shifted by at most 10 ms): the ball visibly touches
the ground at every bounce. All frames keep the same duration, because
browsers stretch very short frame delays (frames of 10 ms or less of a GIF
are shown for 100 ms).

Usage:
    uv run csfmu build bouncing_ball
    uv run python examples/bouncing_ball/make_README_gif.py
    uv run python examples/bouncing_ball/make_README_gif.py --output other.png
"""

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")  # frames are drawn off screen

import matplotlib.pyplot as plt
import numpy as np
from fmpy import read_model_description, simulate_fmu
from matplotlib import patches
from PIL import Image

root = Path(__file__).resolve().parents[2]
# The FMU (built with: uv run csfmu build bouncing_ball), found from this script
fmu_path = str(root / "build" / "bouncing_ball.fmu")

BALL_COLOR = "#6e7781"  # a GitHub gray
GROUND_COLOR = "#6e7781"
TRACE_COLOR = "#848d97"  # GitHub's muted gray, a step lighter

STOP_TIME = 3.0  # the ball rests at 2.558 s
OUTPUT_INTERVAL = 0.001  # fine grid of the FMU's results
FRAME_INTERVAL = 0.02  # 50 fps
HOLD_END_MS = 1000  # the trace alone, after the ball has left, before the next run

# Layout in pixels: the axes fill the figure and use pixel coordinates, so the
# ball is a circle and lies exactly on the ground line
WIDTH_PX, HEIGHT_PX, DPI = 960, 240, 100
BALL_RADIUS_PX = 9.0
GROUND_WIDTH_PX = 3.0
TRACE_WIDTH_PX = 1.5
TRACE_DASH_PX = (5.0, 4.0)  # dash and gap
MARGIN_PX = 6.0

parser = argparse.ArgumentParser(description="Header animation of the README")
parser.add_argument(
    "--output",
    metavar="FILE",
    default=str(root / "docs" / "figures" / "bouncing_ball_header.png"),
    help="animated PNG to write (default: docs/figures/bouncing_ball_header.png)",
)
args = parser.parse_args()

model_description = read_model_description(fmu_path)
start = {
    v.name: v.start for v in model_description.modelVariables if v.start is not None
}
h0 = float(start["h"])

# ── The trajectory, from the FMU ─────────────────────────────────────────────

result = simulate_fmu(
    fmu_path,
    output=["height", "bounces", "t_impact", "resting"],
    stop_time=STOP_TIME,
    output_interval=OUTPUT_INTERVAL,
)
time, height = result["time"], result["height"]
# the last impact, where the ball comes to rest
rest_time = float(result["t_impact"][-1])


def height_at(t: float) -> float:
    """Height at a time on the grid of the results."""
    i = round(t / OUTPUT_INTERVAL)
    assert abs(time[i] - t) < 1e-9, f"{t} is not on the grid"
    return float(height[i])


# Layout in pixels: the time runs from left to right, so that the ball comes
# to rest at the right edge
ground_y = MARGIN_PX + GROUND_WIDTH_PX / 2
floor_y = ground_y + GROUND_WIDTH_PX / 2 + BALL_RADIUS_PX  # ball center at h = 0
top_y = HEIGHT_PX - MARGIN_PX - BALL_RADIUS_PX  # ball center at h = h0
left_x = MARGIN_PX + BALL_RADIUS_PX  # ball center at t = 0
right_x = WIDTH_PX - MARGIN_PX - BALL_RADIUS_PX  # ball center at rest
px_per_m = (top_y - floor_y) / h0
px_per_s = (right_x - left_x) / rest_time

# The ball has left the picture when its left edge passes the right edge
exit_time = (WIDTH_PX + BALL_RADIUS_PX - left_x) / px_per_s

# Frames every 20 ms until the ball has left the picture: (time, height); after
# it comes to rest, its height is 0. The frame nearest to an impact (the last
# one of each step of the grid, where the impacts are closer than that) shows
# the ball at the impact, on the ground; the last impact is where it rests
count = int(np.ceil(exit_time / FRAME_INTERVAL)) + 1
frames = [
    (
        k * FRAME_INTERVAL,
        height_at(k * FRAME_INTERVAL) if k * FRAME_INTERVAL <= rest_time else 0.0,
    )
    for k in range(count)
]
impacts = result["t_impact"][1:][np.diff(result["bounces"]) > 0]
snapped = set()
for t in impacts:
    k = round(float(t) / FRAME_INTERVAL)
    if k < count and k not in snapped:
        frames[k] = (float(t), 0.0)
        snapped.add(k)

# Every frame lasts 20 ms, the first too, so the animation starts with the
# drop; the last one, the trace alone after the ball has left, is held
durations = [1000.0 * FRAME_INTERVAL] * count
durations[-1] = HOLD_END_MS

# The path for the trace: the fine grid of the results (the height is 0 once
# the ball rests) and the impacts, where the ball touches the ground
path = sorted(
    [(float(t), float(h)) for t, h in zip(time, height)]
    + [(float(t), 0.0) for t in impacts]
)
path_t = np.array([t for t, _ in path])
path_h = np.array([h for _, h in path])

# ── Drawing ──────────────────────────────────────────────────────────────────

matplotlib.rcParams["lines.scale_dashes"] = False  # dashes in points, not line widths
points = 72.0 / DPI  # points per pixel

fig = plt.figure(figsize=(WIDTH_PX / DPI, HEIGHT_PX / DPI), dpi=DPI)
fig.patch.set_alpha(0.0)
ax = fig.add_axes((0.0, 0.0, 1.0, 1.0))
ax.set_axis_off()
ax.set_xlim(0.0, WIDTH_PX)
ax.set_ylim(0.0, HEIGHT_PX)
ax.plot(
    [0.0, WIDTH_PX],
    [ground_y, ground_y],
    color=GROUND_COLOR,
    linewidth=GROUND_WIDTH_PX * points,
    solid_capstyle="butt",
)
(trace,) = ax.plot(
    [],
    [],
    color=TRACE_COLOR,
    linewidth=TRACE_WIDTH_PX * points,
    linestyle=(0, tuple(length * points for length in TRACE_DASH_PX)),
    dash_capstyle="butt",
)
ball = patches.Circle((left_x, top_y), BALL_RADIUS_PX, color=BALL_COLOR, zorder=3)
ax.add_patch(ball)

images = []
for t, h in frames:
    x, y = left_x + t * px_per_s, floor_y + h * px_per_m
    ball.center = (x, y)
    # the trace of the ball's center so far, ending under the ball; drawn from
    # the start every frame, so its dashes stay in place
    passed = path_t < t
    trace.set_data(
        np.append(left_x + path_t[passed] * px_per_s, x),
        np.append(floor_y + path_h[passed] * px_per_m, y),
    )
    fig.canvas.draw()
    images.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba()).copy(), "RGBA"))

# An animated PNG with a full alpha channel; every frame replaces the region
# it changes, alpha included (Pillow's default blend "source")
images[0].save(
    args.output,
    save_all=True,
    append_images=images[1:],
    duration=durations,
    loop=0,
)
print(
    f"{len(images)} frames ({len(snapped)} at impacts), "
    f"{sum(durations) / 1000.0:.2f} s per loop, "
    f"{Path(args.output).stat().st_size / 1024:.0f} kB: {args.output}"
)
