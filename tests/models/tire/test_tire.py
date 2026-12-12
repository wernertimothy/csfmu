"""Tests of the tire model: a wheel with a tire on a test rig.

The rig holds the hub velocities v_x, v_y and the load F_z, and applies the
torques; the FMU integrates the wheel spin omega and the deflections u_x, u_y
of the contact patch with LINEARLY_IMPLICIT_EULER in steps of 1 ms:

    d omega/dt = (T_drive - T_brake*tanh(omega/omega_eps) - r*F_x)/J
    d u_x/dt   = (r*omega - v_x) - |v_x|*u_x/sigma_x
    d u_y/dt   = -v_y - |v_x|*u_y/sigma_y

The force follows the simplified Magic Formula of the combined slip
s = |(kappa, alpha)| with kappa = u_x/sigma_x, alpha = u_y/sigma_y (above the
speed of the low-speed damping): F(s) = D*sin(C*atan(B*s)) along the slip,
D = mu(F_z)*F_z, mu = mu0 + mu1*(F_z - Fz0)/Fz0.

The oracles: in a steady state the method's step is 0, so the steady state of
the FMU is the one of the equations, to rounding. There the wheel torque
balances, F_x = -T_brake/r, and the slips are kappa = (r*omega - v_x)/|v_x|
and alpha = -v_y/|v_x|, so the forces follow from the Magic Formula. On the
way, u_y does not depend on the other states, so it follows the recursion of
the linearly implicit Euler method exactly.
"""

import math

import pytest

from tests.fmu_helpers import advance, initialize

STEP = (
    1e-3  # the model's maxStepSize: one step of the integrator per communication step
)
SETTLE = 1.0  # s: the slowest transient of these tests decays like exp(-40/s * t)


def rig(new_fmu, vr, name: str = "rig", **values: float):
    """An initialized FMU with the given parameters and inputs (the others at their start values)."""
    fmu = new_fmu(name)
    if values:
        fmu.setReal([vr(n) for n in values], list(values.values()))
    return initialize(fmu)


def read(fmu, vr, *names: str) -> list[float]:
    return fmu.getReal([vr(n) for n in names])


def peak_force(fmu, vr, f_z: float) -> float:
    """D = mu(F_z)*F_z, with the load sensitivity of the model's parameters."""
    mu0, mu1, fz0 = read(fmu, vr, "mu0", "mu1", "Fz0")
    return (mu0 + mu1 * (f_z - fz0) / fz0) * f_z


def magic_formula(fmu, vr, s: float, d: float) -> float:
    b, c = read(fmu, vr, "B", "C")
    return d * math.sin(c * math.atan(b * s))


def test_braking_force_balances_the_brake_torque(new_fmu, vr) -> None:
    """The default experiment: hub at 25 m/s, T_brake = 1000 N*m. The wheel
    settles where the tire force balances the brake, at the slip the Magic
    Formula needs for that force (the stable side of the peak)."""
    fmu = rig(new_fmu, vr)
    advance(fmu, SETTLE, step_size=STEP)

    r, b, c = read(fmu, vr, "r", "B", "C")
    v_x, f_z, t_brake = read(fmu, vr, "v_x", "F_z", "T_brake")
    d = peak_force(fmu, vr, f_z)
    kappa = -math.tan(math.asin(t_brake / (r * d)) / c) / b

    f_x, slip_x, omega = read(fmu, vr, "F_x", "slip_x", "omega")
    assert f_x == pytest.approx(-t_brake / r, rel=1e-12)
    assert slip_x == pytest.approx(kappa, rel=1e-12)
    assert omega == pytest.approx(v_x * (1.0 + kappa) / r, rel=1e-12)


@pytest.mark.parametrize("degrees", [2.0, 5.0, 10.0])
def test_cornering_force_follows_the_magic_formula(new_fmu, vr, degrees: float) -> None:
    """A slip angle without torque: F_y from the Magic Formula at tan(alpha), no F_x."""
    tan_alpha = math.tan(math.radians(degrees))
    fmu = rig(new_fmu, vr, T_brake=0.0, v_y=-25.0 * tan_alpha)
    advance(fmu, SETTLE, step_size=STEP)

    d = peak_force(fmu, vr, read(fmu, vr, "F_z")[0])
    f_x, f_y, slip_y = read(fmu, vr, "F_x", "F_y", "slip_y")
    assert slip_y == pytest.approx(tan_alpha, rel=1e-12)
    assert f_y == pytest.approx(magic_formula(fmu, vr, tan_alpha, d), rel=1e-12)
    assert abs(f_x) < 1e-9 * d


def test_combined_slip_shares_the_friction(new_fmu, vr) -> None:
    """Braking at a slip angle of 5 degrees: the force points along the slip,
    its magnitude stays below the peak, and less of it is left for cornering."""
    tan_alpha = math.tan(math.radians(5.0))
    fmu = rig(new_fmu, vr, v_y=-25.0 * tan_alpha)
    advance(fmu, SETTLE, step_size=STEP)

    r, f_z, t_brake = read(fmu, vr, "r", "F_z", "T_brake")
    d = peak_force(fmu, vr, f_z)
    f_x, f_y, slip_x, slip_y = read(fmu, vr, "F_x", "F_y", "slip_x", "slip_y")
    assert f_x == pytest.approx(-t_brake / r, rel=1e-12)
    assert slip_y == pytest.approx(tan_alpha, rel=1e-12)
    assert f_y / f_x == pytest.approx(slip_y / slip_x, rel=1e-12)
    assert math.hypot(f_x, f_y) <= d
    assert f_y < magic_formula(fmu, vr, tan_alpha, d)


def test_peak_friction_falls_with_the_load(new_fmu, vr) -> None:
    """At the same slip angle twice the nominal load gives D(2*Fz0)/D(Fz0) =
    2*mu(2*Fz0)/mu(Fz0) = 1.8 times the force (mu1 = -0.1): the slips do not
    depend on the load, the peak force does."""
    tan_alpha = math.tan(math.radians(5.0))
    forces = []
    for load in (1.0, 2.0):
        fmu = rig(new_fmu, vr, f"load_{load}", T_brake=0.0, v_y=-25.0 * tan_alpha)
        fz0 = read(fmu, vr, "Fz0")[0]
        fmu.setReal([vr("F_z")], [load * fz0])
        advance(fmu, SETTLE, step_size=STEP)
        forces.append(read(fmu, vr, "F_y")[0])

    ratio = peak_force(fmu, vr, 2.0 * fz0) / peak_force(fmu, vr, fz0)
    assert ratio == pytest.approx(1.8, rel=1e-12)
    assert forces[1] / forces[0] == pytest.approx(ratio, rel=1e-12)


def test_lateral_slip_builds_up_over_the_relaxation_length(new_fmu, vr) -> None:
    """A slip angle from the start: u_y follows the linearly implicit Euler
    recursion u_(n+1) - u_inf = (u_n - u_inf)/(1 + h*a), a = |v_x|/sigma_y,
    and after one relaxation length of travel it has reached about 1 - 1/e of
    its steady value (exactly so in the limit h -> 0)."""
    tan_alpha = math.tan(math.radians(5.0))
    fmu = rig(new_fmu, vr, T_brake=0.0, v_y=-25.0 * tan_alpha)
    v_x, v_y, sigma_y = read(fmu, vr, "v_x", "v_y", "sigma_y")
    a = abs(v_x) / sigma_y
    u_inf = -v_y / a

    relaxation_steps = round(sigma_y / abs(v_x) / STEP)  # 20 steps of 1 ms
    u = 0.0
    for n in range(100):
        fmu.doStep(currentCommunicationPoint=n * STEP, communicationStepSize=STEP)
        u = u_inf + (u - u_inf) / (1.0 + STEP * a)
        assert read(fmu, vr, "u_y")[0] == pytest.approx(u, rel=1e-12, abs=1e-15 * u_inf)
        if n + 1 == relaxation_steps:
            assert u / u_inf == pytest.approx(1.0 - math.exp(-1.0), abs=0.02)


def test_forces_follow_their_inputs_where_the_dependencies_act(new_fmu, vr) -> None:
    """The declared direct feedthrough (dependsOn = "v_x v_y F_z") acts in part
    of the range only, so the model-independent feedthrough tests skip this
    model (see __init__.py), and this test checks each dependency where it
    acts: below v_low the low-speed damping passes v_x and v_y on to both
    forces, and while the tire slips the load scales them. At 25 m/s the hub
    velocities act through the slips only, not directly.

    Reads right after a set between steps, as csfmu answers them (beyond
    FMI 2.0.5, section 4.2.4, as in tests/integration/test_feedthrough.py).
    """

    def follows(fmu, output: str, input: str) -> bool:
        before = read(fmu, vr, output)[0]
        value = read(fmu, vr, input)[0]
        fmu.setReal([vr(input)], [value + 0.25])
        after = read(fmu, vr, output)[0]
        fmu.setReal([vr(input)], [value])
        return after != before

    # below v_low, after a few steps of braking, so that the wheel slips
    slow = rig(new_fmu, vr, "slow", v_x=0.5, v_y=0.1)
    advance(slow, 0.01, step_size=STEP)
    for output in ("F_x", "F_y"):
        for input in ("v_x", "v_y", "F_z"):
            assert follows(slow, output, input), f"{output} ignores {input} at 0.5 m/s"

    # at 25 m/s, braking at a slip angle: the load only
    fast = rig(new_fmu, vr, "fast", v_y=-2.2)
    advance(fast, 0.01, step_size=STEP)
    for output in ("F_x", "F_y"):
        assert follows(fast, output, "F_z"), f"{output} ignores F_z at 25 m/s"
        for input in ("v_x", "v_y"):
            assert not follows(fast, output, input), (
                f"{output} follows {input} at 25 m/s"
            )


def test_free_rolling_wheel_keeps_its_speed(new_fmu, vr) -> None:
    fmu = rig(new_fmu, vr, T_brake=0.0)
    advance(fmu, SETTLE, step_size=STEP)

    r, v_x, f_z = read(fmu, vr, "r", "v_x", "F_z")
    f_x, f_y, omega = read(fmu, vr, "F_x", "F_y", "omega")
    assert abs(f_x) < 1e-9 * f_z
    assert f_y == 0.0
    assert omega == pytest.approx(v_x / r, rel=1e-12)


def test_braked_wheel_at_standstill_stays_at_rest(new_fmu, vr) -> None:
    """Nothing moves, nothing pushes: the forces stay exactly 0."""
    fmu = rig(new_fmu, vr, v_x=0.0)
    for n in range(100):
        fmu.doStep(currentCommunicationPoint=n * STEP, communicationStepSize=STEP)
        assert read(fmu, vr, "F_x", "F_y", "omega", "u_x", "u_y") == [0.0] * 5


def test_tire_without_load_has_no_force(new_fmu, vr) -> None:
    """A wheel off the ground: the brake stops it, the tire transmits nothing."""
    fmu = rig(new_fmu, vr, F_z=0.0, v_y=-1.0)
    for n in range(200):
        fmu.doStep(currentCommunicationPoint=n * STEP, communicationStepSize=STEP)
        assert read(fmu, vr, "F_x", "F_y") == [0.0, 0.0]
    assert read(fmu, vr, "omega")[0] < read(fmu, vr, "v_x")[0] / read(fmu, vr, "r")[0]


def test_short_relaxation_lengths_brake_to_the_same_steady_state(new_fmu, vr) -> None:
    """sigma = 1 mm, the stiff setting (the tire relaxes at 25000 1/s): in steps
    of 1 ms the force rises to its steady value without overshooting it."""
    fmu = rig(new_fmu, vr, sigma_x=1e-3, sigma_y=1e-3)
    r, t_brake = read(fmu, vr, "r", "T_brake")
    steady = -t_brake / r

    smallest = 0.0
    for n in range(round(SETTLE / STEP)):
        fmu.doStep(currentCommunicationPoint=n * STEP, communicationStepSize=STEP)
        smallest = min(smallest, read(fmu, vr, "F_x")[0])
    assert read(fmu, vr, "F_x")[0] == pytest.approx(steady, rel=1e-12)
    assert smallest >= steady * (1.0 + 1e-12)
