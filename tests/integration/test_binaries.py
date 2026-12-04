"""Model-independent tests of the binaries of the FMU (FMI 2.0.5, section 2.3).

The expected folders come from FMPy's view of this machine (fmpy.platform,
fmpy.platform_tuple), not from the packager, which they check.
"""

import zipfile
from pathlib import Path, PurePosixPath

import fmpy


def binaries(path_to_fmu: Path) -> dict[str, list[str]]:
    """The files in the folders under binaries/ of the FMU, by folder."""
    folders: dict[str, list[str]] = {}
    with zipfile.ZipFile(path_to_fmu) as archive:
        for name in archive.namelist():
            parts = PurePosixPath(name).parts
            if parts[0] == "binaries":
                folders.setdefault(parts[1], []).append("/".join(parts[2:]))
    return folders


def test_binaries_are_in_the_folders_of_this_platform(
    path_to_fmu: Path, model_description
) -> None:
    """x86 has standardized folder names (win64, linux64, darwin64; ...32 for 32-bit).

    64-bit ARM has none in FMI 2.0, so it uses its platform tuple
    (aarch64-darwin, ...), plus a copy in the 64-bit folder, from which FMPy
    loads an FMI 2.0 binary also on ARM. Each folder holds the library of the
    model and nothing else.
    """
    if fmpy.architecture in ("x86_64", "x86"):
        expected = {fmpy.platform}
    else:
        expected = {fmpy.platform_tuple, fmpy.platform}

    folders = binaries(path_to_fmu)
    assert set(folders) == expected

    library = (
        model_description.coSimulation.modelIdentifier + fmpy.sharedLibraryExtension
    )
    for folder, files in folders.items():
        assert files == [library], f"binaries/{folder}"
