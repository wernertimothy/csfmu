"""The cost of the simulation through FMI: the log category logStatistics.

Every fmi2DoStep logs the counts of its work, and fmi2Terminate the total
and each count's largest value in one step (see docs/csfmu_statistics.md).
"""

from fmpy.fmi2 import fmi2OK

from tests.fmu_helpers import (
    COUNT_NAMES,
    advance,
    initialize,
    logged_counts,
    set_debug_logging,
)

STEPS = 3
STEP_SIZE = 0.01


def statistics_only(new_fmu, log: list):
    """An initialized FMU that logs logStatistics only: all categories off, then it on."""
    fmu = new_fmu(log=log)
    assert set_debug_logging(fmu, [], logging_on=False) == fmi2OK
    assert set_debug_logging(fmu, ["logStatistics"]) == fmi2OK
    initialize(fmu)
    return fmu


def test_every_step_logs_its_cost(new_fmu) -> None:
    """One logStatistics message per fmi2DoStep, with every count, and at least one integration step."""
    log = []
    fmu = statistics_only(new_fmu, log)
    log.clear()

    advance(fmu, STEPS * STEP_SIZE, step_size=STEP_SIZE)

    assert [(status, category) for status, category, _ in log] == [
        (fmi2OK, "logStatistics")
    ] * STEPS, log
    for what, counts in logged_counts(log):
        assert what.startswith("Step from "), what
        assert counts["steps"] >= 1, what


def test_terminate_logs_the_total_and_the_largest_step(new_fmu) -> None:
    """fmi2Terminate logs the total, and the largest value of each count in one step."""
    log = []
    fmu = statistics_only(new_fmu, log)
    log.clear()
    advance(fmu, STEPS * STEP_SIZE, step_size=STEP_SIZE)
    steps = [counts for _, counts in logged_counts(log)]
    log.clear()

    fmu.terminate()

    assert [what for what, _ in logged_counts(log)] == ["Total", "Largest in one step"]
    (_, total), (_, largest) = logged_counts(log)
    for name in COUNT_NAMES:
        assert largest[name] == max(step[name] for step in steps), name
        # the total also counts the work outside fmi2DoStep (the outputs, the
        # initialization); steps and trials of a location are done in it only
        assert total[name] >= sum(step[name] for step in steps), name
    for name in ("steps", "rejectedSteps", "locationTrials"):
        assert total[name] == sum(step[name] for step in steps), name
