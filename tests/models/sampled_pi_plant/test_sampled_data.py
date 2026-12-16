"""Tests of the sampled-data update with the sampled_pi_plant model.

    plant:       tau*dx/dt = -x + k*u_c
    controller:  at t_k = k*T_s:  e_k = r - x(t_k),  u_c = Kp*e_k + Ki*I_k,
                 I_(k+1) = I_k + T_s*e_k,  n = n + 1

u_c is held between the samples, so the plant can be solved exactly over a
sample period: x_(k+1) = a*x_k + k*(1 - a)*u_c,k with a = exp(-T_s/tau). The
oracle iterates this recursion and propagates the plant from the last
sample to the communication point.

A sample hit at a communication point is processed at the start of the step
that begins there: the outputs read at t_k show the control signal of the
sample before, and the sample at t_k sees the inputs set at t_k. So at a
communication point t the hits in [0, t) have been processed.
"""

import math

import pytest

from tests.fmu_helpers import advance, initialize

# The sample time of the model definition (not a variable of the FMU; its
# default experiment suggests it as the step size, see the first test)
SAMPLE_TIME = 0.1

# Sample hits within this distance count as being at a communication point,
# as in the FMU (src/simulation.c)
HIT_TOLERANCE = 1e-9 * SAMPLE_TIME

# Accuracy of the plant's integration (RUNGE_KUTTA_4, maxStepSize 0.01):
# measured 1.8e-11 for every communication step size below
TOLERANCE = 1e-9


def hits_before(t: float) -> int:
    """Number of sample hits k*T_s in [0, t), up to HIT_TOLERANCE."""
    n = 0
    while n * SAMPLE_TIME < t - HIT_TOLERANCE:
        n += 1
    return n


def oracle(fmu, vr, t: float, reference=lambda k: 1.0) -> tuple[float, float, int]:
    """y, u and n at the communication point t from the exact recursion.

    reference(k) is the input r that the sample at t_k sees.
    """
    tau, k, Kp, Ki = fmu.getReal([vr("tau"), vr("k"), vr("Kp"), vr("Ki")])
    n = hits_before(t)
    a = math.exp(-SAMPLE_TIME / tau)
    x, integral, u_c = 0.0, 0.0, 0.0
    for sample in range(n):
        if sample > 0:
            x = a * x + k * (1 - a) * u_c
        e = reference(sample) - x
        u_c = Kp * e + Ki * integral
        integral += SAMPLE_TIME * e
    last_sample = (n - 1) * SAMPLE_TIME if n else 0.0
    decay = math.exp(-(t - last_sample) / tau)
    return x * decay + k * (1 - decay) * u_c, u_c, n


def read_results(fmu, vr) -> tuple[float, float, int]:
    y, u = fmu.getReal([vr("y"), vr("u")])
    return y, u, fmu.getInteger([vr("n")])[0]


def test_default_experiment_suggests_the_sample_time(model_description) -> None:
    """The step size of the default experiment is the sample time (FMI 2.0 has no field for it)."""
    assert model_description.defaultExperiment.stepSize == str(SAMPLE_TIME)


@pytest.mark.parametrize(
    "step_size",
    [SAMPLE_TIME, 2.5 * SAMPLE_TIME, 0.3 * SAMPLE_TIME],
    ids=["h=Ts", "h=2.5Ts", "h=0.3Ts"],
)
def test_trajectory_matches_the_exact_recursion(initialized_fmu, vr, step_size) -> None:
    """At every communication point, aligned with a sample hit or not, y and u follow the recursion.

    h = T_s: every communication point is a hit; h = 2.5*T_s: every other
    one is; h = 0.3*T_s: every tenth one is, and a hit lies inside the other steps.
    """
    fmu = initialized_fmu
    steps = round(3.0 / step_size)
    for j in range(steps):
        fmu.doStep(
            currentCommunicationPoint=j * step_size, communicationStepSize=step_size
        )
        t = (j + 1) * step_size
        y, u, n = read_results(fmu, vr)
        y_exact, u_exact, n_exact = oracle(fmu, vr, t)
        assert n == n_exact, f"t = {t}"
        assert y == pytest.approx(y_exact, abs=TOLERANCE), f"t = {t}"
        assert u == pytest.approx(u_exact, abs=TOLERANCE), f"t = {t}"


def test_hit_at_a_communication_point_is_processed_by_the_next_step(
    initialized_fmu, vr
) -> None:
    """With h = T_s, the outputs at t_k show the sample before t_k; the step from t_k takes the sample at t_k."""
    fmu = initialized_fmu
    r, Kp = fmu.getReal([vr("r"), vr("Kp")])

    # at the start no sample has been taken yet: u is the start value of u_c
    assert read_results(fmu, vr)[1:] == (0.0, 0)

    # the step from 0 takes the sample at 0 (x = 0, I = 0): u_c = Kp*r
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=SAMPLE_TIME)
    _, u, n = read_results(fmu, vr)
    assert n == 1
    assert u == Kp * r

    # the sample at 0.1 is taken by the next step, not by the one that ended there
    fmu.doStep(currentCommunicationPoint=SAMPLE_TIME, communicationStepSize=SAMPLE_TIME)
    assert read_results(fmu, vr)[2] == 2


def test_sample_at_a_communication_point_sees_the_input_set_there(
    initialized_fmu, vr
) -> None:
    """r set to 2 at t = 1.0, a sample hit: the sample at 1.0 already uses r = 2."""
    fmu = initialized_fmu
    end = advance(fmu, 1.0, step_size=SAMPLE_TIME)
    fmu.setReal([vr("r")], [2.0])
    reference = lambda k: 1.0 if k < 10 else 2.0

    advance(fmu, 1.0, step_size=SAMPLE_TIME, start=end)

    y, u, n = read_results(fmu, vr)
    y_exact, u_exact, n_exact = oracle(fmu, vr, 2.0, reference)
    assert n == n_exact == 20
    assert y == pytest.approx(y_exact, abs=TOLERANCE)
    assert u == pytest.approx(u_exact, abs=TOLERANCE)


def test_master_that_sums_up_its_steps_gets_every_sample_once(
    initialized_fmu, vr
) -> None:
    """Communication points from a running sum (t += h) miss the hits by rounding; no hit is taken twice or skipped.

    With h = 0.3*T_s, the sum lands up to about 1e-15 behind the hits at
    0.6, 0.9, ... (instead of on them), which must still count as the hit.
    """
    fmu = initialized_fmu
    step_size = 0.3 * SAMPLE_TIME
    t = 0.0
    for _ in range(round(3.0 / step_size)):
        fmu.doStep(currentCommunicationPoint=t, communicationStepSize=step_size)
        t += step_size
        y, u, n = read_results(fmu, vr)
        y_exact, u_exact, n_exact = oracle(fmu, vr, t)
        assert n == n_exact, f"t = {t!r}"
        assert y == pytest.approx(y_exact, abs=TOLERANCE), f"t = {t!r}"
        assert u == pytest.approx(u_exact, abs=TOLERANCE), f"t = {t!r}"


def test_restored_state_with_a_pending_hit_repeats_the_step(new_fmu, vr) -> None:
    """An FMU state saved at a hit that the next step processes repeats that step bit for bit."""
    fmu = initialize(new_fmu())
    end = advance(fmu, 0.5, step_size=SAMPLE_TIME)
    state = fmu.getFMUstate()

    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=SAMPLE_TIME)
    first = read_results(fmu, vr)

    fmu.setFMUstate(state)
    fmu.doStep(currentCommunicationPoint=end, communicationStepSize=SAMPLE_TIME)
    assert read_results(fmu, vr) == first
    assert first[2] == 6
    fmu.freeFMUstate(state)


@pytest.mark.parametrize(
    "step_size",
    [2.5 * SAMPLE_TIME, 0.3 * SAMPLE_TIME],
    ids=["h=2.5Ts", "h=0.3Ts"],
)
def test_sample_inside_a_step_sees_the_interpolated_input(
    initialized_fmu, vr, step_size
) -> None:
    """A ramp r = rho*t, set at every communication point t_j as its value
    and its first derivative (fmi2SetRealInputDerivatives): the step moves r
    along it, so a sample hit inside the step sees r at its own time,
    rho*k*T_s. Holding r would give it the value of the step's start."""
    rho = 0.5
    fmu = initialized_fmu
    on_the_ramp = lambda k: rho * k * SAMPLE_TIME

    def held(k: int) -> float:
        """r of the start of the step that processes the hit at k*T_s."""
        j = math.floor((k * SAMPLE_TIME + HIT_TOLERANCE) / step_size)
        return rho * j * step_size

    steps = round(3.0 / step_size)
    for j in range(steps):
        fmu.setReal([vr("r")], [rho * j * step_size])
        fmu.setRealInputDerivatives([vr("r")], [1], [rho])
        fmu.doStep(
            currentCommunicationPoint=j * step_size, communicationStepSize=step_size
        )
        t = (j + 1) * step_size
        y, u, n = read_results(fmu, vr)
        y_exact, u_exact, n_exact = oracle(fmu, vr, t, on_the_ramp)
        assert n == n_exact, f"t = {t}"
        assert y == pytest.approx(y_exact, abs=TOLERANCE), f"t = {t}"
        assert u == pytest.approx(u_exact, abs=TOLERANCE), f"t = {t}"

    y_held, _, _ = oracle(fmu, vr, t, held)
    assert abs(y_held - y) > 1e3 * TOLERANCE
