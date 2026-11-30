"""Tests of the van_der_pol model: the limit cycle for mu = 1.

    dx1/dt = x2,  dx2/dt = mu*(1 - x1^2)*x2 - x1,  y1 = x1,  y2 = x2

From x = (2, 0) the solution approaches the limit cycle within a few
periods. For mu = 1 the period of the limit cycle is 6.6633 and its amplitude
max|x1| = 2.0086 (reference values from SciPy's Radau at rtol = 1e-9).
"""

import itertools
import math

PERIOD = 6.6633
AMPLITUDE = 2.0086

# Communication step: the steps of the integrator (ROS34PW2) end at every
# communication point, so they are at most this long
STEP_SIZE = 0.01

# From here on the solution is on the limit cycle (the reference values are
# reached to well below the tolerances of the tests)
TRANSIENT = 20.0


def simulate(fmu, vr, stop_time: float):
    """Simulate from 0 to stop_time; return the times and the outputs y1, y2."""
    outputs = [vr("y1"), vr("y2")]
    times, y1, y2 = [], [], []
    for k in range(round(stop_time / STEP_SIZE) + 1):
        if k > 0:
            fmu.doStep(
                currentCommunicationPoint=(k - 1) * STEP_SIZE,
                communicationStepSize=STEP_SIZE,
            )
        position, velocity = fmu.getReal(outputs)
        times.append(k * STEP_SIZE)
        y1.append(position)
        y2.append(velocity)
    return times, y1, y2


def times_of_the_maxima(times, y1, y2) -> list[float]:
    """The times at which y1 has a maximum: y2 = dy1/dt crosses 0 downward.

    The crossing is interpolated linearly between the communication points.
    """
    maxima = []
    for k in range(1, len(times)):
        if y2[k - 1] > 0.0 >= y2[k] and y1[k] > 0.0:
            fraction = y2[k - 1] / (y2[k - 1] - y2[k])
            maxima.append(times[k - 1] + fraction * (times[k] - times[k - 1]))
    return maxima


def test_period_of_the_limit_cycle(initialized_fmu, vr) -> None:
    """The time between two maxima of y1 on the limit cycle is the period."""
    times, y1, y2 = simulate(initialized_fmu, vr, stop_time=TRANSIENT + 3 * PERIOD)

    maxima = [t for t in times_of_the_maxima(times, y1, y2) if t > TRANSIENT]
    periods = [later - earlier for earlier, later in itertools.pairwise(maxima)]

    assert len(periods) >= 2
    for period in periods:
        assert abs(period - PERIOD) <= 2e-4, f"period {period}"


def test_amplitude_of_the_limit_cycle(initialized_fmu, vr) -> None:
    """On the limit cycle, |y1| reaches 2.0086 on both sides."""
    times, y1, _ = simulate(initialized_fmu, vr, stop_time=TRANSIENT + 2 * PERIOD)

    on_cycle = [abs(value) for t, value in zip(times, y1) if t > TRANSIENT]

    assert abs(max(on_cycle) - AMPLITUDE) <= 1e-4
    assert all(math.isfinite(value) for value in y1)
