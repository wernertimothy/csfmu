"""Checks of the FMU under test by tools that csfmu did not write.

- VDMCheck2 (INTO-CPS Association, FMI-VDM-Model) checks the
  modelDescription.xml against the XML schema and a formal model (VDM-SL) of
  the static semantics of FMI 2.0: the combinations of causality,
  variability, initial and start, the declared types and units, and the
  model structure.
- fmusim (Modelica Association) is an importer of its own: it validates the
  FMU (the ZIP archive, the schema and the semantics of the
  modelDescription.xml) and simulates it with its own master.

FMPy, which the other tests use, checks the FMU too. Each further tool is
optional where the tests run: the tests of a tool that is not installed are
skipped, unless the environment variable CSFMU_REQUIRE_CHECKERS names it
(names separated by spaces: "fmusim vdmcheck2"), as in CI. fmusim is found
on the PATH; VDMCheck2 through CSFMU_VDMCHECK2_JAR, the path of its
vdmcheck2.jar, and java on the PATH. .github/scripts/install_checkers.py
installs both.
"""

import csv
import math
import os
import shutil
import subprocess
from pathlib import Path

import pytest
from csfmu.simulate import simulate

# Longest time a tool may take for one FMU, in seconds
TIMEOUT = 600


def available(tool: str, missing: str | None) -> None:
    """Skips the test if the tool is missing, or fails it if CSFMU_REQUIRE_CHECKERS names the tool."""
    if missing is None:
        return
    if tool in os.environ.get("CSFMU_REQUIRE_CHECKERS", "").split():
        pytest.fail(f"{tool} is required by CSFMU_REQUIRE_CHECKERS, but {missing}")
    pytest.skip(missing)


@pytest.fixture
def fmusim() -> str:
    """The path of the fmusim executable."""
    path = shutil.which("fmusim")
    available("fmusim", None if path else "fmusim is not on the PATH")
    return path


@pytest.fixture
def vdmcheck2() -> list[str]:
    """The command that runs VDMCheck2."""
    jar = os.environ.get("CSFMU_VDMCHECK2_JAR")
    java = shutil.which("java")
    if not jar:
        missing = "CSFMU_VDMCHECK2_JAR is not set"
    elif not Path(jar).is_file():
        missing = f"CSFMU_VDMCHECK2_JAR names no file: {jar}"
    elif not java:
        missing = "java is not on the PATH"
    else:
        missing = None
    available("vdmcheck2", missing)
    return [java, "-jar", jar]


def run(command: list[str]) -> subprocess.CompletedProcess:
    """Runs a tool and returns its result, with stdout and stderr as text."""
    return subprocess.run(
        command, capture_output=True, text=True, timeout=TIMEOUT, check=False
    )


def output_of(result: subprocess.CompletedProcess) -> str:
    """What the tool printed, for the message of a failed assertion."""
    return f"exit code {result.returncode}\n{result.stdout}\n{result.stderr}"


def test_vdmcheck2_finds_no_errors(path_to_fmu, vdmcheck2, tmp_path) -> None:
    """VDMCheck2 finds no error in the modelDescription.xml.

    It exits with 0 and reports "No errors found." for a correct FMU, and
    with 1 and one line per broken rule otherwise. Its translation into VDM-SL
    goes into the test's own folder (-v): without it, VDMCheck2 writes a file
    "null" into its installation folder.
    """
    result = run(
        [*vdmcheck2, "-v", str(tmp_path / "modelDescription.vdmsl"), str(path_to_fmu)]
    )

    assert result.returncode == 0, output_of(result)
    assert "No errors found." in result.stdout, output_of(result)


def test_fmusim_validates_the_fmu(path_to_fmu, fmusim) -> None:
    """fmusim validates the ZIP archive and the schema and semantics of the modelDescription.xml.

    It lists one line per check, [PASS] or [FAIL], and exits with 1 if one
    failed.
    """
    result = run([fmusim, "validate", str(path_to_fmu)])

    assert result.returncode == 0, output_of(result)
    assert "[FAIL]" not in result.stdout + result.stderr, output_of(result)


def fmusim_outputs(path: Path) -> tuple[list[float], dict[str, list[float]]]:
    """The times and the output columns of an output file of fmusim."""
    with path.open(newline="") as file:
        rows = list(csv.DictReader(file))
    times = [float(row["time"]) for row in rows]
    columns = {
        name: [float(row[name]) for row in rows] for name in rows[0] if name != "time"
    }
    return times, columns


def test_fmusim_simulation_agrees_with_csfmu_simulate(
    path_to_fmu, model_description, fmusim, tmp_path
) -> None:
    """fmusim, with a master of its own, gets the outputs that csfmu simulate records.

    Both run the default experiment, at the communication points start +
    k*stepSize with the inputs at their start values. fmusim steps by the
    difference of two communication points, csfmu simulate by the step size
    itself, so the end of a step can differ by a rounding error of the time,
    and the trajectories by what the model makes of it. That stays within
    the tolerance of the default experiment, relative to the largest value of
    each output over the run; a chaotic model (lorenz_attractor) amplifies
    it the most.
    """
    experiment = model_description.defaultExperiment
    start = float(experiment.startTime)
    stop = float(experiment.stopTime)
    step = float(experiment.stepSize)
    tolerance = float(experiment.tolerance)
    output_file = tmp_path / "fmusim.csv"

    result = run(
        [
            fmusim,
            "simulate",
            "--interface-type",
            "cs",
            "--start-time",
            repr(start),
            "--stop-time",
            repr(stop),
            "--output-interval",
            repr(step),
            "--output-file",
            str(output_file),
            str(path_to_fmu),
        ]
    )
    assert result.returncode == 0, output_of(result)
    times, columns = fmusim_outputs(output_file)

    reference = simulate(path_to_fmu, start=start, stop=stop, step=step)
    assert reference.error is None, reference.error

    outputs = [
        v.name for v in model_description.modelVariables if v.causality == "output"
    ]
    assert sorted(columns) == sorted(outputs)
    assert len(times) == len(reference.times)
    for time, expected in zip(times, reference.times, strict=True):
        assert abs(time - expected) <= 1e-9 * max(1.0, abs(expected))

    names = [variable.name for variable in reference.variables]
    for name, values in columns.items():
        expected = [float(row[names.index(name)]) for row in reference.rows]
        scale = max([1.0, *(abs(value) for value in expected if not math.isnan(value))])
        for time, value, reference_value in zip(times, values, expected, strict=True):
            if math.isnan(reference_value):
                assert math.isnan(value), f"{name} at t = {time}"
            else:
                assert abs(value - reference_value) <= tolerance * scale, (
                    f"{name} at t = {time}: fmusim {value!r}, "
                    f"csfmu simulate {reference_value!r}"
                )
