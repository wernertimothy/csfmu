"""Helpers shared by the FMPy tests: typed variable access, initialization and stepping.

Status codes and status kinds are not defined here, they come from fmpy.fmi2
(fmi2OK, fmi2Discard, fmi2DoStepStatus, fmi2LastSuccessfulTime, ...).
"""

import ctypes
import importlib
import math

import fmpy.fmi2

# Enumeration variables are accessed like Integer variables (FMI 2.0)
GETTERS = {
    "Real": "getReal",
    "Integer": "getInteger",
    "Enumeration": "getInteger",
    "Boolean": "getBoolean",
    "String": "getString",
}
SETTERS = {
    "Real": "setReal",
    "Integer": "setInteger",
    "Enumeration": "setInteger",
    "Boolean": "setBoolean",
    "String": "setString",
}

# Longest text a String variable can hold, in bytes of UTF-8: the struct field
# is char[MODEL_STRING_SIZE] including the terminating '\0' (include/model.h)
MAX_STRING_BYTES = 255


def read(fmu, variable):
    """Read a variable with the getter that matches its type.

    FMPy returns the text of a String variable as UTF-8 bytes; it is decoded to str.
    """
    value = getattr(fmu, GETTERS[variable.type])([variable.valueReference])[0]
    if variable.type == "String":
        return value.decode("utf-8")
    return value


def write(fmu, variable, value) -> None:
    """Write a variable with the setter that matches its type."""
    getattr(fmu, SETTERS[variable.type])([variable.valueReference], [value])


def read_all(fmu, model_description) -> dict:
    """Read every variable of the FMU, keyed by name."""
    return {v.name: read(fmu, v) for v in model_description.modelVariables}


def start_value(variable):
    """Start value from the modelDescription.xml, converted to a Python value."""
    if variable.type == "String":
        return variable.start
    if variable.type == "Boolean":
        return variable.start == "true"
    if variable.type in ("Integer", "Enumeration"):
        return int(variable.start)
    return float(variable.start)


def enumeration_values(variable) -> list[int]:
    """The values of the items of an enumeration variable, in the order of the items."""
    return [int(item.value) for item in variable.declaredType.items]


def enumeration_variables(model_description) -> list:
    """The variables whose type is an enumeration."""
    return [v for v in model_description.modelVariables if v.type == "Enumeration"]


def model_test_setting(model_name: str, name: str, default=None):
    """A setting that the test package of a model (tests/models/<model>/__init__.py)
    gives the model-independent tests, or default if it gives none."""
    try:
        package = importlib.import_module(f"tests.models.{model_name}")
    except ModuleNotFoundError:
        return default
    return getattr(package, name, default)


def changed_value(variable, value=None):
    """A value that differs from value (default: the start value) and respects max.

    Real variables change by 0.25, Integer variables by 1, Boolean variables
    flip, Enumeration variables take the value of the next item (cyclic),
    String variables get "_changed" appended (or lose their last character if
    that would not fit).
    """
    if value is None:
        value = start_value(variable)
    if variable.type == "String":
        changed = value + "_changed"
        return changed if len(changed.encode()) <= MAX_STRING_BYTES else value[:-1]
    if variable.type == "Boolean":
        return not value
    if variable.type == "Enumeration":
        values = enumeration_values(variable)
        return values[(values.index(value) + 1) % len(values)]
    step = 1 if variable.type == "Integer" else 0.25
    if variable.max is not None and value + step > float(variable.max):
        return value - step
    return value + step


def without_strings(variables) -> list:
    """The variables that are not of type String.

    The tests that set every variable to changed_value() and then initialize
    leave String variables out: which texts are valid depends on the model
    (e.g. the name of a file that must exist), so a changed text may make the
    initialization fail. The model's own tests cover its String variables.
    """
    return [v for v in variables if v.type != "String"]


def is_nan(value) -> bool:
    """Whether value is a Real value that is NaN (e.g. an output that cannot be computed yet)."""
    return isinstance(value, float) and math.isnan(value)


def variables_with(model_description, causality: str, type: str | None = None) -> list:
    """The variables of a causality, optionally only those of one type."""
    return [
        v
        for v in model_description.modelVariables
        if v.causality == causality and (type is None or v.type == type)
    ]


def states(model_description) -> list:
    """The continuous states: continuous local variables with a start value.

    States, discrete states and local variables share causality="local".
    initial tells the states ("exact" or "approx") from the local variables
    ("calculated"), variability the states ("continuous") from the discrete
    states ("discrete").

    The algebraic variables of a model with algebraic equations are among
    them: csfmu publishes them as continuous local variables with
    initial="approx", and lists no <Derivatives> that would tell them from
    the states. To the master they are states with initial="approx": guesses
    that can be set before the initialization, which replaces them.
    """
    return [
        v
        for v in model_description.modelVariables
        if v.causality == "local"
        and v.initial in ("exact", "approx")
        and v.variability == "continuous"
    ]


def discrete_states(model_description) -> list:
    """The discrete states: discrete local variables with a start value (see states)."""
    return [
        v
        for v in model_description.modelVariables
        if v.causality == "local"
        and v.initial in ("exact", "approx")
        and v.variability == "discrete"
    ]


def approx_states(model_description) -> list:
    """The states and discrete states whose start value the initialization may replace."""
    return [
        v
        for v in states(model_description) + discrete_states(model_description)
        if v.initial == "approx"
    ]


def calculated_parameters(model_description) -> list:
    """The calculated parameters: computed from the parameters, read-only."""
    return variables_with(model_description, "calculatedParameter")


def local_variables(model_description) -> list:
    """The local variables: computed by the model (initial="calculated"), read-only."""
    return [
        v
        for v in model_description.modelVariables
        if v.causality == "local" and v.initial == "calculated"
    ]


def settable_before_initialization(model_description) -> list:
    """The variables csfmu accepts before fmi2EnterInitializationMode.

    These are the parameters, the inputs and all states and discrete states,
    but not the local variables and the calculated parameters. FMI 2.0.5
    (section 4.2.4) lets the master set the start and guess values there,
    which are the parameters and the (discrete) states; csfmu accepts the
    inputs as well, which the standard leaves to Initialization Mode ("this
    does not include inputs").
    """
    settable = {
        id(v) for v in states(model_description) + discrete_states(model_description)
    }
    return [
        v
        for v in model_description.modelVariables
        if v.causality in ("parameter", "input") or id(v) in settable
    ]


def settable_in_initialization_mode(model_description) -> list:
    """The variables the integration tool may set in initialization mode.

    These are the parameters, the inputs and the states and discrete states
    with initial="exact" (FMI 2.0.5, section 4.2.4): one with initial="approx"
    can only be set before.
    """
    approx = {id(v) for v in approx_states(model_description)}
    return [
        v
        for v in settable_before_initialization(model_description)
        if id(v) not in approx
    ]


def initialize(fmu, **setup):
    """Run fmi2SetupExperiment, fmi2EnterInitializationMode and fmi2ExitInitializationMode.

    The keyword arguments go to setupExperiment (startTime defaults to 0).
    Returns the FMU.
    """
    setup.setdefault("startTime", 0.0)
    fmu.setupExperiment(**setup)
    fmu.enterInitializationMode()
    fmu.exitInitializationMode()
    return fmu


def advance(fmu, duration: float, step_size: float = 0.01, start: float = 0.0) -> float:
    """Do communication steps of step_size from start for duration; return the end time.

    The communication points are start + k*step_size.
    """
    steps = round(duration / step_size)
    for k in range(steps):
        fmu.doStep(
            currentCommunicationPoint=start + k * step_size,
            communicationStepSize=step_size,
        )
    return start + steps * step_size


def do_step_status(fmu, time: float, step_size: float) -> int:
    """fmi2DoStep returning its status.

    FMU2Slave.doStep drops the status and raises only for statuses above
    fmi2Warning, so the low-level call is used.
    """
    return fmu.fmi2DoStep(fmu.component, time, step_size, fmpy.fmi2.fmi2True)


def set_debug_logging(fmu, categories: list[str], logging_on: bool = True) -> int:
    """fmi2SetDebugLogging(logging_on, categories) returning its status.

    An empty list switches all categories. FMU2Slave.setDebugLogging drops
    the status, so the low-level call is used.
    """
    names = (ctypes.c_char_p * len(categories))(*(c.encode() for c in categories))
    logging = fmpy.fmi2.fmi2True if logging_on else fmpy.fmi2.fmi2False
    return fmu.fmi2SetDebugLogging(fmu.component, logging, len(categories), names)


# The counts of the work in a logStatistics message, in the order the FMU
# writes them (see modelCounts in include/model.h)
COUNT_NAMES = (
    "derivatives",
    "jacobians",
    "decompositions",
    "steps",
    "rejectedSteps",
    "newtonIterations",
    "locationTrials",
    "residuals",
    "algebraicIterations",
    "algebraicJacobians",
    "dampedTrials",
)


def parse_counts(message: str) -> tuple[str, dict[str, int]]:
    """Split a logStatistics message "what: name=value ..." into what and the counts.

    Every count must be there, in the order of COUNT_NAMES.
    """
    what, _, counts = message.partition(": ")
    pairs = [item.split("=") for item in counts.split()]
    assert [name for name, _ in pairs] == list(COUNT_NAMES), message
    return what, {name: int(value) for name, value in pairs}


def logged_counts(log: list) -> list[tuple[str, dict[str, int]]]:
    """The logStatistics messages of a log of (status, category, message), parsed."""
    return [
        parse_counts(message)
        for _, category, message in log
        if category == "logStatistics"
    ]
