import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

HEADER = (
    Path(__file__).resolve().parents[2]
    / "external"
    / "fmi2"
    / "src"
    / "fmi2Functions.h"
)

# The banners of fmi2Functions.h above its common, Model Exchange and
# Co-Simulation functions. The header has them twice, above the #define of the
# names and above the declarations
COMMON_BANNER = "Common Functions"
MODEL_EXCHANGE_BANNER = "Functions for FMI2 for Model Exchange"
CO_SIMULATION_BANNER = "Functions for FMI2 for Co-Simulation"


def fmi2_functions() -> tuple[set[str], set[str]]:
    """(required, declared): the functions a Co-Simulation FMU must export, and
    all functions of fmi2Functions.h.

    FMI 2.0.5, section 2.3: "it is required that all functions specified for
    Model Exchange and/or Co-Simulation are present, even if they are only
    needed for capabilities that the FMU does not support". A Co-Simulation
    FMU needs the common functions and those of Co-Simulation; csfmu also
    exports the Model Exchange functions.
    """
    text = HEADER.read_text(encoding="utf-8")
    part = {
        COMMON_BANNER: set(),
        MODEL_EXCHANGE_BANNER: set(),
        CO_SIMULATION_BANNER: set(),
    }
    current = COMMON_BANNER
    pattern = re.compile(
        rf"({COMMON_BANNER}|{MODEL_EXCHANGE_BANNER}|{CO_SIMULATION_BANNER})"
        r"|FMI2_Export\s+\w+TYPE\s+(fmi2\w+)\s*;"
    )
    # Every declaration belongs to the banner last seen above it
    for match in pattern.finditer(text):
        if match[1]:
            current = match[1]
        else:
            part[current].add(match[2])

    common = part[COMMON_BANNER]
    model_exchange = part[MODEL_EXCHANGE_BANNER]
    co_simulation = part[CO_SIMULATION_BANNER]

    # the parse found each part of the header
    assert "fmi2Instantiate" in common
    assert "fmi2SetTime" in model_exchange
    assert "fmi2DoStep" in co_simulation

    required = common | co_simulation
    return required, required | model_exchange


def exported_symbols(binary: Path) -> list[str]:
    """The names a shared library exports: nm on Linux and macOS, dumpbin on Windows."""
    if sys.platform == "win32":
        output = subprocess.run(
            ["dumpbin", "/exports", str(binary)],
            capture_output=True,
            text=True,
            check=True,
        ).stdout
        # The rows of the table are "ordinal hint RVA name", in a Debug build
        # followed by "= <the incremental-linking thunk>"
        row = re.compile(r"^\s*\d+\s+[0-9A-Fa-f]+\s+[0-9A-Fa-f]{8}\s+(\S+)")
        return [match[1] for line in output.splitlines() if (match := row.match(line))]

    # macOS nm has no --defined-only, its equivalent is -U
    flags = ["-gU"] if sys.platform == "darwin" else ["-g", "--defined-only"]
    output = subprocess.run(
        ["nm", *flags, str(binary)], capture_output=True, text=True, check=True
    ).stdout

    # Each line is "<address> <type> <name>"; macOS prefixes C names with an underscore
    symbols = [line.split()[-1] for line in output.splitlines() if line.strip()]
    if sys.platform == "darwin":
        symbols = [symbol.removeprefix("_") for symbol in symbols]
    return symbols


@pytest.mark.skipif(
    shutil.which("dumpbin" if sys.platform == "win32" else "nm") is None,
    reason="requires nm (dumpbin on Windows)",
)
def test_exports_are_the_fmi2_functions(unzipdir: Path, model_description) -> None:
    """
    Static test: the FMU binary exports every function a Co-Simulation FMU
    must have, and nothing but functions of fmi2Functions.h.

    Exported internals (MODEL_DEFINITION, newModel, ...) would let two FMUs of
    this template collide when an importer loads them into one process.
    """
    required, declared = fmi2_functions()

    model_identifier = model_description.coSimulation.modelIdentifier
    binaries = [
        path
        for path in unzipdir.glob(f"binaries/*/{model_identifier}.*")
        if path.suffix in (".so", ".dylib", ".dll")
    ]
    assert binaries, (
        f"No binary for '{model_identifier}' found in {unzipdir / 'binaries'}"
    )

    for binary in binaries:
        symbols = set(exported_symbols(binary))

        missing = sorted(required - symbols)
        assert not missing, f"{binary.name} does not export {missing}"

        others = sorted(symbols - declared)
        assert not others, f"{binary.name} exports more than fmi2Functions.h: {others}"
