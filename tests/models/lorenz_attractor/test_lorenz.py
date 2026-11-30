"""Tests of the lorenz_attractor model: a chaotic model on DORMAND_PRINCE_5.

    dx/dt = sigma*(y - x),  dy/dt = x*(rho - z) - y,  dz/dt = x*y - beta*z

with sigma = 10, rho = 28, beta = 8/3. The solution is chaotic, so it has no
closed form; the tests use what is known exactly:

- On the z-axis (x = y = 0) the solution stays there: z(t) = z0*exp(-beta*t)
- The equations are invariant under (x, y, z) -> (-x, -y, z), and every
  operation of the integrator is sign-symmetric (IEEE rounding is), so a
  mirrored start gives the mirrored trajectory bit for bit
- The fixed points stay where they are
- The error follows the tolerance (against a run at 1e-12)
- Two starts that differ by 1e-6 separate exponentially (the butterfly effect)
"""

import math

import numpy as np

from tests.fmu_helpers import initialize

SIGMA, RHO, BETA = 10.0, 28.0, 8.0 / 3.0
STEP_SIZE = 0.01


def simulate(new_fmu, vr, start, stop_time, step_size=STEP_SIZE, tolerance=None):
    """The outputs (x, y, z) at every communication point from 0 to stop_time."""
    fmu = new_fmu(f"start_{start}_tolerance_{tolerance}_step_{step_size}")
    fmu.setReal([vr("state_x"), vr("state_y"), vr("state_z")], list(start))
    setup = {} if tolerance is None else {"tolerance": tolerance}
    initialize(fmu, **setup)
    outputs = [vr("x"), vr("y"), vr("z")]
    values = [fmu.getReal(outputs)]
    for k in range(round(stop_time / step_size)):
        fmu.doStep(
            currentCommunicationPoint=k * step_size, communicationStepSize=step_size
        )
        values.append(fmu.getReal(outputs))
    return np.array(values)


def test_on_the_z_axis_z_decays_exponentially(new_fmu, vr) -> None:
    """x = y = 0 stays exactly; z = z0*exp(-beta*t) (measured: 5.2e-11 relative)."""
    values = simulate(new_fmu, vr, (0.0, 0.0, 10.0), 5.0)
    time = np.arange(len(values)) * STEP_SIZE
    exact = 10.0 * np.exp(-BETA * time)

    assert np.all(values[:, 0] == 0.0) and np.all(values[:, 1] == 0.0)
    assert np.max(np.abs(values[:, 2] - exact) / exact) <= 1e-9


def test_mirrored_start_gives_the_mirrored_trajectory_bit_for_bit(new_fmu, vr) -> None:
    """Over 30 s, well into the chaos, where any asymmetry would grow to O(10)."""
    original = simulate(new_fmu, vr, (1.0, 1.0, 1.0), 30.0)
    mirrored = simulate(new_fmu, vr, (-1.0, -1.0, 1.0), 30.0)

    assert np.array_equal(mirrored[:, 0], -original[:, 0])
    assert np.array_equal(mirrored[:, 1], -original[:, 1])
    assert np.array_equal(mirrored[:, 2], original[:, 2])


def test_fixed_points_stay(new_fmu, vr) -> None:
    """The origin stays exactly; C+- = (+-c, +-c, rho - 1), c = sqrt(beta*(rho - 1)),
    are unstable, but rounding at the start grows only like exp(0.094*t)."""
    assert np.all(simulate(new_fmu, vr, (0.0, 0.0, 0.0), 10.0) == 0.0)

    c = math.sqrt(BETA * (RHO - 1.0))
    for sign in (1.0, -1.0):
        point = np.array([sign * c, sign * c, RHO - 1.0])
        values = simulate(new_fmu, vr, tuple(point), 10.0)
        assert np.max(np.abs(values - point)) <= 1e-8


def test_error_follows_the_tolerance(new_fmu, vr) -> None:
    """At t = 2 in one communication step, against a run at tolerance 1e-12.

    Measured: 7.1e-5 at 1e-6 and 4.9e-8 at 1e-9.
    """

    def final(tolerance):
        values = simulate(new_fmu, vr, (1.0, 1.0, 1.0), 2.0, 2.0, tolerance)
        return values[-1]

    reference = final(1e-12)
    loose = np.linalg.norm(final(1e-6) - reference)
    tight = np.linalg.norm(final(1e-9) - reference)

    assert tight < 1e-6, f"error {tight} at tolerance 1e-9"
    assert tight < loose / 100.0, f"error {loose} at 1e-6, {tight} at 1e-9"


def test_starts_that_differ_by_1e_6_separate(new_fmu, vr) -> None:
    """The butterfly effect, at a tolerance far below the difference.

    Measured largest separation: 2.0e-5 up to t = 10, 5.3e-4 up to t = 18,
    then 51 within t = 20 ... 30 (the size of the attractor).
    """
    first = simulate(new_fmu, vr, (1.0, 1.0, 1.0), 30.0, tolerance=1e-10)
    second = simulate(new_fmu, vr, (1.0 + 1e-6, 1.0, 1.0), 30.0, tolerance=1e-10)
    separation = np.linalg.norm(first - second, axis=1)
    time = np.arange(len(separation)) * STEP_SIZE

    assert separation[time <= 10.0].max() < 1e-4
    assert separation[time >= 20.0].max() > 10.0
