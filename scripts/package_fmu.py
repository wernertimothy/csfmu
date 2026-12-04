import os
import platform
import shutil
import sys
import zipfile

# Per operating system (platform.system()): the prefix of its standardized
# folder names, its name in a platform tuple and the extension of a library
SYSTEMS = {
    "Windows": ("win", "windows", ".dll"),
    "Darwin": ("darwin", "darwin", ".dylib"),
    "Linux": ("linux", "linux", ".so"),
}


def binary_folders(machine: str, system: str) -> list[str]:
    """The folders under binaries/ that get the library built on this machine.

    FMI 2.0.5, section 2.3: "The following names are standardized: for
    Windows: "win32", "win64", for Linux: "linux32", "linux64", for Macintosh:
    "darwin32", "darwin64", where "32" stands for "32-bit x86" and "64" for
    "64-bit x86" respectively. For any other platforms the "platform tuples"
    defined in the FMI 3.0 Specification [...] should be used."

    x86 gets its standardized name. 64-bit ARM gets its platform tuple
    (aarch64-<system>) and a copy in the 64-bit folder, because FMPy loads an
    FMI 2.0 binary only from win64, linux64 or darwin64, also on ARM. The
    machine is the one the FMU is built on: csfmu does not cross-compile.

    Raises ValueError for a machine or system without an FMI 2.0 folder name.
    """
    if system not in SYSTEMS:
        raise ValueError(
            f"no FMI 2.0 binaries folder for the operating system {system!r}"
        )
    prefix, tuple_system, _ = SYSTEMS[system]
    arch = machine.lower()
    if arch in ("x86_64", "amd64"):
        return [f"{prefix}64"]
    if arch in ("x86", "i386", "i686"):
        return [f"{prefix}32"]
    if arch in ("arm64", "aarch64"):
        return [f"aarch64-{tuple_system}", f"{prefix}64"]
    raise ValueError(
        f"no FMI 2.0 binaries folder for the machine {machine!r} on {system}"
    )


def package_fmu(lib_path, model_desc_path, output_dir, fmu_name, resources_dir=None):
    """Package FMU according to FMI 2.0 standard.

    The library goes into the folders binary_folders() names for this
    machine. If resources_dir is an existing folder, its content becomes the
    folder resources/ of the FMU. A model without such a folder gets none.
    """
    try:
        platform_names = binary_folders(platform.machine(), platform.system())
    except ValueError as error:
        print(f"Error packaging FMU: {error}", file=sys.stderr)
        return 1
    lib_ext = SYSTEMS[platform.system()][2]

    # Create temporary work directory
    work_dir = os.path.join(output_dir, "fmu_temp")
    if os.path.exists(work_dir):
        shutil.rmtree(work_dir)
    os.makedirs(work_dir)

    try:
        # Copy library to each platform directory
        lib_file = lib_path if os.path.isfile(lib_path) else lib_path + lib_ext
        if not os.path.exists(lib_file):
            raise FileNotFoundError(f"Library not found: {lib_file}")

        for pname in platform_names:
            binaries_dir = os.path.join(work_dir, "binaries", pname)
            os.makedirs(binaries_dir)
            shutil.copy2(lib_file, binaries_dir)

        # Copy modelDescription.xml to root
        if not os.path.exists(model_desc_path):
            raise FileNotFoundError(
                f"modelDescription.xml not found: {model_desc_path}"
            )
        shutil.copy2(model_desc_path, work_dir)

        # Copy the model's data files (FMI 2.0, section 2.1.5: the "resources"
        # directory of the unzipped FMU archive)
        if resources_dir is not None and os.path.isdir(resources_dir):
            shutil.copytree(resources_dir, os.path.join(work_dir, "resources"))

        # Create zip file
        zip_path = os.path.join(output_dir, f"{fmu_name}.zip")
        with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zipf:
            for root, dirs, files in os.walk(work_dir):
                for file in files:
                    file_path = os.path.join(root, file)
                    arcname = os.path.relpath(file_path, work_dir)
                    zipf.write(file_path, arcname)

        # Rename to .fmu
        fmu_path = os.path.join(output_dir, f"{fmu_name}.fmu")
        if os.path.exists(fmu_path):
            os.remove(fmu_path)
        shutil.move(zip_path, fmu_path)

        print(f"Successfully created FMU: {fmu_path}")
        return 0

    except OSError as e:
        print(f"Error packaging FMU: {e}", file=sys.stderr)
        return 1
    finally:
        # Clean up temporary directory
        if os.path.exists(work_dir):
            shutil.rmtree(work_dir)


if __name__ == "__main__":
    if len(sys.argv) not in (5, 6):
        print(
            "Usage: package_fmu.py <lib_path> <model_desc_path> <output_dir> <fmu_name>"
            " [<resources_dir>]"
        )
        sys.exit(1)

    sys.exit(package_fmu(*sys.argv[1:]))
