"""Tests of the state events with the bouncing_ball model.

    dh/dt = v,   dv/dt = -g;   at an impact (h = 0, v < 0): v+ = -e*v-

The ball comes to rest on the floor when it would leave it slower than
v_min. Dropped from h0 at rest, it hits the floor at

    t_1 = sqrt(2*h0/g),   t_(n+1) = t_n + 2*e^n*v_1/g,   v_1 = sqrt(2*g*h0)

and with the defaults it rests after 24 impacts, just before the
accumulation time t_inf = t_1 + 2*v_1*e/(g*(1 - e)) = 2.5586 s.

The FMU finds the impacts as state events of its indicator z = -h. RUNGE_KUTTA_4
is exact on the parabolas between them, so the impact times differ from the
analytic ones only by the location: each impact comes at most
max(1e-12, 1e-11*|t|) late, and the next flight starts there, so the delays
add up over the bounces (at most 5.4e-10 for the 24 impacts, measured in
Python with exact parabolas). The speed of each rebound is exact: the model
takes it from the speed at the floor, not from where the impact was found.
"""

import math

import pytest

from tests.fmu_helpers import advance, initialize

# Start values of the model
G, E, H0, V_MIN = 9.81, 0.7, 1.0, 1e-3

STOP = 3.0

# Largest error of the impact times, and of the height between them, at the
# communication points. Measured with communication steps of 0.001, 0.01,
# 0.1 and 3: impact times 2.5e-10, 2.1e-10, 2.1e-10 and 2.3e-10, heights
# 2.2e-11, 2.2e-11 and 1.7e-11. The tolerances lie just above the worst case
# of the location (every impact a full tolerance late, in Python with exact
# parabolas): 5.4e-10 for the impact times, 5.1e-11 and 4.9e-11 for the
# heights at the communication points of 0.01 and 0.1. A rebound with the
# speed where the impact is found, instead of the speed at the floor, fails
# them: impact times 9.9e-10 to 1.2e-9, heights 7.3e-11 and 6.6e-11
IMPACT_TOLERANCE = 6e-10
HEIGHT_TOLERANCE = 6e-11


def impact_times() -> list[float]:
    """The analytic times of the impacts until the ball rests."""
    v1 = math.sqrt(2 * G * H0)
    times = [math.sqrt(2 * H0 / G)]
    n = 1
    while E**n * v1 >= V_MIN:
        times.append(times[-1] + 2 * E**n * v1 / G)
        n += 1
    return times


IMPACTS = impact_times()
ACCUMULATION_TIME = IMPACTS[0] + 2 * math.sqrt(2 * G * H0) * E / (G * (1 - E))


def exact_height(t: float) -> float:
    """h(t) of the analytic solution."""
    if t <= IMPACTS[0]:
        return H0 - G / 2 * t * t
    for n in range(len(IMPACTS) - 1):
        if IMPACTS[n] <= t < IMPACTS[n + 1]:
            s = t - IMPACTS[n]
            return E ** (n + 1) * math.sqrt(2 * G * H0) * s - G / 2 * s * s
    return 0.0


def read_impacts(fmu, vr) -> tuple[int, float, bool]:
    bounces = fmu.getInteger([vr("bounces")])[0]
    t_impact = fmu.getReal([vr("t_impact")])[0]
    resting = fmu.getBoolean([vr("resting")])[0]
    return bounces, t_impact, resting


def test_the_analytic_solution_rests_after_24_impacts_before_the_accumulation_time() -> (
    None
):
    """The oracle itself: 24 impacts, the last one just before t_inf = 2.5586 s."""
    assert len(IMPACTS) == 24
    assert ACCUMULATION_TIME == pytest.approx(2.5586, abs=1e-4)
    assert IMPACTS[-1] < ACCUMULATION_TIME


@pytest.mark.parametrize("step", [0.001, 0.01, 0.1])
def test_impact_times_match_the_analytic_ones(new_fmu, vr, step: float) -> None:
    """At every communication point, the time of the last impact is the analytic one."""
    fmu = initialize(new_fmu())
    observed = set()

    for k in range(round(STOP / step)):
        fmu.doStep(currentCommunicationPoint=k * step, communicationStepSize=step)
        bounces, t_impact, _ = read_impacts(fmu, vr)
        if bounces > 0:
            assert t_impact == pytest.approx(IMPACTS[bounces - 1], abs=IMPACT_TOLERANCE)
            observed.add(bounces)

    assert bounces == len(IMPACTS)
    assert len(observed) > 1


@pytest.mark.parametrize("step", [0.01, 0.1])
def test_height_follows_the_parabolas_between_the_impacts(
    new_fmu, vr, step: float
) -> None:
    fmu = initialize(new_fmu())

    for k in range(round(STOP / step)):
        fmu.doStep(currentCommunicationPoint=k * step, communicationStepSize=step)
        t = (k + 1) * step
        height = fmu.getReal([vr("height")])[0]
        assert height == pytest.approx(exact_height(t), abs=HEIGHT_TOLERANCE), (
            f"t = {t}"
        )
        assert height >= 0.0


def test_ball_rests_after_the_accumulation_time(initialized_fmu, vr) -> None:
    """After the last impact the ball lies still: no NaN, no further events, the run finishes."""
    fmu = initialized_fmu

    advance(fmu, STOP)

    bounces, t_impact, resting = read_impacts(fmu, vr)
    assert resting
    assert bounces == len(IMPACTS)
    assert t_impact == pytest.approx(IMPACTS[-1], abs=IMPACT_TOLERANCE)
    assert t_impact < ACCUMULATION_TIME
    assert fmu.getReal([vr("height"), vr("velocity")]) == [0.0, 0.0]


def test_one_communication_step_finds_every_impact(new_fmu, vr) -> None:
    """The events are found inside the step: the master needs no communication point near them."""
    fmu = initialize(new_fmu())

    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=STOP)

    bounces, t_impact, resting = read_impacts(fmu, vr)
    assert (bounces, resting) == (len(IMPACTS), True)
    assert t_impact == pytest.approx(IMPACTS[-1], abs=IMPACT_TOLERANCE)


def test_a_lower_restitution_ends_the_bounces_sooner(new_fmu, vr) -> None:
    """e = 0.5: the speed falls below v_min after 13 impacts (0.5^13 * 4.43 m/s = 5.4e-4 m/s)."""
    fmu = new_fmu()
    fmu.setReal([vr("e")], [0.5])
    initialize(fmu)

    advance(fmu, STOP, step_size=0.1)

    bounces, _, resting = read_impacts(fmu, vr)
    assert (bounces, resting) == (13, True)
