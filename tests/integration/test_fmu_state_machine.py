"""Model-independent tests of the FMU state machine.

A call that is not allowed in the current state returns fmi2Error. From then
on the FMU is in the error state: it can only be reset or freed (reading
variables stays possible).
"""

import math

import fmpy
import pytest
from fmpy.fmi1 import FMICallException
from fmpy.fmi2 import (
    fmi2DoStepStatus,
    fmi2Error,
    fmi2LastSuccessfulTime,
    fmi2OK,
    fmi2PendingStatus,
    fmi2Terminated,
    fmi2Warning,
)

from tests.conftest import logging_callbacks
from tests.fmu_helpers import do_step_status, initialize, read, set_debug_logging


def test_cannot_do_step_before_exiting_initialization_mode(new_fmu) -> None:
    """fmi2DoStep is not allowed in initialization mode."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()

    with pytest.raises(FMICallException):
        fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)


def test_cannot_enter_initialization_mode_after_exiting(initialized_fmu) -> None:
    """Initialization mode can only be entered from the instantiated state."""
    with pytest.raises(FMICallException):
        initialized_fmu.enterInitializationMode()


def test_cannot_setup_experiment_after_entering_initialization_mode(new_fmu) -> None:
    """fmi2SetupExperiment must be called before fmi2EnterInitializationMode."""
    fmu = new_fmu()
    fmu.setupExperiment(startTime=0.0)
    fmu.enterInitializationMode()

    with pytest.raises(FMICallException):
        fmu.setupExperiment(startTime=1.0)


def test_cannot_do_step_after_terminate(initialized_fmu) -> None:
    """After fmi2Terminate the FMU can only be reset or freed."""
    initialized_fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)
    initialized_fmu.terminate()

    with pytest.raises(FMICallException):
        initialized_fmu.doStep(
            currentCommunicationPoint=0.01, communicationStepSize=0.01
        )


def test_error_state_is_kept_until_reset(initialized_fmu, model_description) -> None:
    """After an error every call fails until the FMU is reset."""
    # cause an error: wrong call sequence
    with pytest.raises(FMICallException):
        initialized_fmu.enterInitializationMode()

    # calls that would have been fine before now fail
    with pytest.raises(FMICallException):
        initialized_fmu.doStep(
            currentCommunicationPoint=0.0, communicationStepSize=0.01
        )
    with pytest.raises(FMICallException):
        initialized_fmu.terminate()

    # variables can still be read for diagnosis
    read(initialized_fmu, model_description.modelVariables[0])

    # reset is the way out
    initialized_fmu.reset()
    initialize(initialized_fmu)
    initialized_fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)


def test_cannot_step_beyond_stop_time(new_fmu) -> None:
    """If a stop time is defined, a step that ends behind it is an error."""
    fmu = initialize(new_fmu(), stopTime=0.1)

    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.1)

    with pytest.raises(FMICallException):
        fmu.doStep(currentCommunicationPoint=0.1, communicationStepSize=0.1)


def test_can_step_exactly_to_stop_time(new_fmu) -> None:
    """Rounding errors of the master clock do not trigger the stop time check."""
    fmu = initialize(new_fmu(), stopTime=1.0)

    time = 0.0
    for _ in range(10):
        assert do_step_status(fmu, time, 0.1) == fmi2OK
        time += 0.1  # ends at 0.9999999999999999


def test_step_must_start_at_the_internal_clock(initialized_fmu) -> None:
    """currentCommunicationPoint must be the end of the previous step."""
    initialized_fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.1)

    with pytest.raises(FMICallException):
        initialized_fmu.doStep(currentCommunicationPoint=0.5, communicationStepSize=0.1)


@pytest.mark.parametrize("step_size", [0.0, -0.1, float("nan"), float("inf")])
def test_step_size_must_be_positive_and_finite(initialized_fmu, step_size) -> None:
    with pytest.raises(FMICallException):
        initialized_fmu.doStep(
            currentCommunicationPoint=0.0, communicationStepSize=step_size
        )


def test_clock_does_not_drift_at_large_times(new_fmu) -> None:
    """The clock check uses a relative tolerance and follows the master clock."""
    start = 1.0e7
    fmu = initialize(new_fmu(), startTime=start)

    time = start
    for _ in range(200):
        assert do_step_status(fmu, time, 0.001) == fmi2OK
        time += 0.001


@pytest.mark.parametrize("start", [0.0, 1.0e6])
@pytest.mark.parametrize("master", ["accumulated", "multiplied"])
def test_master_clock_rounding_is_silent(new_fmu, start, master) -> None:
    """The usual master clocks (t += h and t = t0 + k*h) differ from the FMU clock
    by rounding at most, so every step returns fmi2OK and no clock warning."""
    step_size = 1e-3
    fmu = initialize(new_fmu(), startTime=start)

    time = start
    for k in range(10_000):
        if master == "multiplied":
            time = start + k * step_size
        assert do_step_status(fmu, time, step_size) == fmi2OK, (
            f"step {k} at t = {time!r}"
        )
        if master == "accumulated":
            time += step_size


def test_clock_difference_beyond_rounding_is_reported(new_fmu) -> None:
    """A mismatch within the tolerance but far above rounding is accepted with fmi2Warning."""
    log = []
    fmu = initialize(new_fmu(log=log), startTime=1000.0)

    def clock_warnings() -> list:
        return [entry for entry in log if "differs from environment clock" in entry[2]]

    # tolerance at t = 1000 is 1e-6; the warning threshold for h = 1e-3 is 1e-9
    assert do_step_status(fmu, 1000.0 + 1e-7, 1e-3) == fmi2Warning
    warnings = clock_warnings()
    assert len(warnings) == 1, log
    assert warnings[0][:2] == (fmi2Warning, "logStatusWarning")

    # the FMU continued from the environment clock, so the next step matches exactly
    assert do_step_status(fmu, 1000.0 + 1e-7 + 1e-3, 1e-3) == fmi2OK
    assert len(clock_warnings()) == 1


def assert_instantiation_fails(
    fmu_class,
    unzipdir,
    model_description,
    guid: str | None = None,
    instance_name: str = "rejected",
    log: list | None = None,
) -> None:
    """fmi2Instantiate fails (the GUID defaults to the right one).

    If a list is given as log, the messages of the failed call are appended
    to it (a failed fmi2Instantiate logs even with logging off). A failed
    fmi2Instantiate leaves no instance to free, so the library is unloaded
    here.
    """
    fmu = fmu_class(
        guid=model_description.guid if guid is None else guid,
        unzipDirectory=unzipdir,
        modelIdentifier=model_description.coSimulation.modelIdentifier,
        instanceName=instance_name,
    )
    try:
        with pytest.raises(Exception, match="Failed to instantiate model"):
            if log is None:
                fmu.instantiate()
            else:
                fmu.instantiate(callbacks=logging_callbacks(log))
    finally:
        fmu.freeLibrary()


def test_model_exchange_is_rejected(unzipdir, model_description) -> None:
    """The FMU is Co-Simulation only: instantiating it as Model Exchange fails."""
    assert_instantiation_fails(fmpy.fmi2.FMU2Model, unzipdir, model_description)


def test_wrong_guid_is_rejected(unzipdir, model_description) -> None:
    """The GUID protects against a modelDescription.xml of another build.

    The error names both GUIDs, so a stale modelDescription.xml is easy to spot.
    """
    log = []
    wrong = "{00000000-0000-0000-0000-000000000000}"
    assert_instantiation_fails(
        fmpy.fmi2.FMU2Slave, unzipdir, model_description, guid=wrong, log=log
    )

    errors = [entry for entry in log if entry[0] == fmi2Error]
    assert len(errors) == 1, log
    assert errors[0][1] == "logStatusError"
    assert f"'{model_description.guid}'" in errors[0][2], errors[0][2]
    assert f"'{wrong}'" in errors[0][2], errors[0][2]


def test_empty_instance_name_is_rejected(unzipdir, model_description) -> None:
    assert_instantiation_fails(
        fmpy.fmi2.FMU2Slave, unzipdir, model_description, instance_name=""
    )


@pytest.mark.parametrize(
    "capability, call",
    [
        ("canRunAsynchronuously", lambda fmu: fmu.cancelStep()),
    ],
    ids=[
        "fmi2CancelStep",
    ],
)
def test_unsupported_functions_fail(
    initialized_fmu, model_description, capability, call
) -> None:
    """Functions of capabilities the FMU does not have return fmi2Error.

    The capability flag tells the integration tool not to call them. Update
    this test in the task that implements the capability and sets the flag.
    """
    assert not getattr(model_description.coSimulation, capability)

    with pytest.raises(FMICallException):
        call(initialized_fmu)


def test_unknown_log_category_is_ignored(new_fmu) -> None:
    """An unknown log category only causes a warning; the FMU stays usable."""
    fmu = new_fmu()
    assert set_debug_logging(fmu, ["logEvents", "noSuchCategory"]) == fmi2Warning
    fmu.setupExperiment(startTime=0.0)


def test_only_enabled_log_categories_reach_the_logger(new_fmu) -> None:
    """With only logStatusWarning enabled, events and calls are not logged, warnings are.

    One category alone takes two calls: all off, then that one on.
    """
    log = []
    fmu = new_fmu(log=log)
    assert set_debug_logging(fmu, [], logging_on=False) == fmi2OK
    assert set_debug_logging(fmu, ["logStatusWarning"]) == fmi2OK
    log.clear()

    # an invalid tolerance is ignored with a warning
    initialize(fmu, tolerance=math.nan)
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)

    assert [category for _, category, _ in log] == ["logStatusWarning"], log


# FMPy raises for every status above fmi2Warning, also from its low-level
# calls; the message names the status
FAILED_WITH_ERROR = r"status 3 \(error\)"


def provoke_error(fmu) -> None:
    """fmi2DoStep from 0.5, where the FMU's clock is not (it is at 0 or 0.01): fmi2Error."""
    with pytest.raises(FMICallException, match=FAILED_WITH_ERROR):
        do_step_status(fmu, 0.5, 0.01)


def test_errors_are_logged_with_logging_off(new_fmu) -> None:
    """With loggingOn = fmi2False an error still reports its reason, and nothing else is logged."""
    log = []
    fmu = initialize(new_fmu(log=log, logging_on=False))

    provoke_error(fmu)

    assert len(log) == 1, log
    status, category, message = log[0]
    assert (status, category) == (fmi2Error, "logStatusError"), log
    assert "does not match environment clock (0.5)" in message, message


@pytest.mark.parametrize(
    "categories",
    [[], ["logStatusError"], ["logAll"]],
    ids=["all", "logStatusError", "logAll"],
)
def test_errors_are_not_logged_after_an_explicit_switch_off(
    new_fmu, categories
) -> None:
    """Switching the errors off is the integration tool's choice, and the FMU follows it."""
    log = []
    fmu = initialize(new_fmu(log=log))
    assert set_debug_logging(fmu, categories, logging_on=False) == fmi2OK
    log.clear()

    provoke_error(fmu)

    assert log == []


def logged_categories_of_a_warning_a_step_and_an_error(fmu, log: list) -> set[str]:
    """The categories of what the FMU logs for a warning, a successful step and an error."""
    log.clear()
    # an invalid tolerance is ignored with a warning; the initialization logs events
    initialize(fmu, tolerance=math.nan)
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)
    provoke_error(fmu)
    return {category for _, category, _ in log}


def test_switching_a_category_off_keeps_the_others(new_fmu) -> None:
    """fmi2SetDebugLogging(fmi2False, {logFmi2Call}) switches off the calls only."""
    log = []
    fmu = new_fmu(log=log)
    assert set_debug_logging(fmu, ["logFmi2Call"], logging_on=False) == fmi2OK

    categories = logged_categories_of_a_warning_a_step_and_an_error(fmu, log)

    assert categories == {
        "logEvents",
        "logStatusWarning",
        "logStatusError",
        "logStatistics",
    }, log


def test_switching_a_category_on_keeps_the_others(new_fmu) -> None:
    """Categories switched on one after the other add up, and the errors stay on."""
    log = []
    fmu = new_fmu(log=log, logging_on=False)
    assert set_debug_logging(fmu, ["logStatusWarning"]) == fmi2OK
    assert set_debug_logging(fmu, ["logEvents"]) == fmi2OK

    categories = logged_categories_of_a_warning_a_step_and_an_error(fmu, log)

    assert categories == {"logEvents", "logStatusWarning", "logStatusError"}, log


def test_switching_off_needs_the_array_of_categories(new_fmu) -> None:
    """nCategories > 0 with categories = NULL is an error in both directions."""
    fmu = new_fmu()

    with pytest.raises(FMICallException, match=FAILED_WITH_ERROR):
        fmu.fmi2SetDebugLogging(fmu.component, fmpy.fmi2.fmi2False, 1, None)


def test_logging_can_be_switched_off(new_fmu) -> None:
    """After fmi2SetDebugLogging(fmi2False) the FMU does not log at all, not even warnings."""
    log = []
    fmu = new_fmu(log=log)
    fmu.setDebugLogging(loggingOn=False, categories=[])
    log.clear()

    initialize(fmu, tolerance=math.nan)
    fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.01)

    assert log == []


def test_status_queries(initialized_fmu) -> None:
    """Status of a synchronous slave: last step finished, clock, not terminated."""
    initialized_fmu.doStep(currentCommunicationPoint=0.0, communicationStepSize=0.25)

    assert initialized_fmu.getStatus(fmi2DoStepStatus) == fmi2OK
    assert initialized_fmu.getRealStatus(fmi2LastSuccessfulTime) == 0.25
    assert initialized_fmu.getBooleanStatus(fmi2Terminated) == 0
    assert initialized_fmu.getStringStatus(fmi2PendingStatus) in (b"", "")

    # a status kind that is not available is answered with fmi2Discard,
    # which does not put the FMU into the error state
    with pytest.raises(FMICallException):
        initialized_fmu.getIntegerStatus(fmi2DoStepStatus)
    with pytest.raises(FMICallException):
        initialized_fmu.getRealStatus(fmi2Terminated)

    initialized_fmu.doStep(currentCommunicationPoint=0.25, communicationStepSize=0.25)
