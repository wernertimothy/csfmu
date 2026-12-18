"""Installs the tools that check the FMUs besides FMPy: fmusim and VDMCheck2.

    uv run python .github/scripts/install_checkers.py <folder> <tool>...

<tool> is fmusim or vdmcheck2. Each is a pinned release, downloaded from
GitHub into <folder>, checked against its SHA-256 and unpacked there. In a
GitHub Actions job the script puts fmusim on the PATH of the steps that follow
($GITHUB_PATH) and sets CSFMU_VDMCHECK2_JAR ($GITHUB_ENV), where
tests/integration/test_independent_checkers.py looks for the tools; elsewhere
it prints these settings.

VDMCheck2 is a Java program: it needs java on the PATH.
"""

import hashlib
import os
import platform
import stat
import sys
import urllib.request
import zipfile
from pathlib import Path

FMUSIM_VERSION = "0.18.0"
# The asset of every platform of the CI runners and its SHA-256: the digest
# GitHub lists for the release asset, checked against a download
FMUSIM_ASSETS = {
    ("Linux", "x86_64"): (
        "fmusim-x86_64-linux.zip",
        "8754bfb0ba590487740617501f836c68b5c05d2cf63ff64d30de10155c53bff3",
    ),
    ("Darwin", "arm64"): (
        "fmusim-aarch64-darwin.zip",
        "e4e4e79dc2bb59b78b3ee64373ce5e1100c25a86ea589031e4e33a4a44207e6a",
    ),
    ("Windows", "AMD64"): (
        "fmusim-x86_64-windows.zip",
        "a00850af244972102b7c2325171d343501b19849d6ddfab424737a727bf8c557",
    ),
}

VDMCHECK2_VERSION = "1.1.3"
# GitHub lists no digest for this asset, which is older than GitHub's
# digests: the SHA-256 is that of the asset as downloaded on 2026-12-18
VDMCHECK2_ASSET = (
    "vdmcheck2-1.1.3-distribution-rules.zip",
    "53916d61e7f46ff12e010b05646085e27f808acde6069d47f4ee9e45ae98e7d5",
)


def download(url: str, sha256: str, archive: Path) -> None:
    """Downloads url to archive, if its SHA-256 is the pinned one; exits otherwise."""
    with urllib.request.urlopen(url) as response:
        data = response.read()
    digest = hashlib.sha256(data).hexdigest()
    if digest != sha256:
        sys.exit(f"{url}: the SHA-256 is {digest}, not the pinned {sha256}")
    archive.write_bytes(data)


def unpack(url: str, sha256: str, folder: Path) -> None:
    """Downloads a ZIP archive into folder and unpacks it there."""
    folder.mkdir(parents=True, exist_ok=True)
    archive = folder / url.rsplit("/", 1)[1]
    download(url, sha256, archive)
    with zipfile.ZipFile(archive) as content:
        content.extractall(folder)


def install_fmusim(folder: Path) -> Path:
    """Installs fmusim into folder/fmusim and returns the folder of the executable."""
    system, machine = platform.system(), platform.machine()
    if (system, machine) not in FMUSIM_ASSETS:
        sys.exit(f"no fmusim release asset is pinned for {system} on {machine}")
    name, sha256 = FMUSIM_ASSETS[system, machine]
    target = folder / "fmusim"
    unpack(
        f"https://github.com/modelica/fmusim/releases/download/v{FMUSIM_VERSION}/{name}",
        sha256,
        target,
    )
    # A ZIP archive keeps no permissions: the executable must be made one
    executable = target / ("fmusim.exe" if system == "Windows" else "fmusim")
    executable.chmod(
        executable.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH
    )
    return target


def install_vdmcheck2(folder: Path) -> Path:
    """Installs VDMCheck2 into folder and returns the path of vdmcheck2.jar."""
    name, sha256 = VDMCHECK2_ASSET
    unpack(
        "https://github.com/INTO-CPS-Association/FMI-VDM-Model/releases/download/"
        f"Release/{VDMCHECK2_VERSION}/{name}",
        sha256,
        folder,
    )
    jar = folder / f"vdmcheck-{VDMCHECK2_VERSION}" / "vdmcheck2.jar"
    if not jar.is_file():
        sys.exit(f"{name} has no {jar.relative_to(folder)}")
    return jar


def append(variable: str, line: str, hint: str) -> None:
    """Appends line to the file that the environment variable names (GitHub Actions), or prints hint."""
    path = os.environ.get(variable)
    if path:
        with open(path, "a", encoding="utf-8") as file:
            file.write(line + "\n")
    else:
        print(hint)


def main(arguments: list[str]) -> None:
    tools = {"fmusim", "vdmcheck2"}
    if len(arguments) < 2 or not set(arguments[1:]) <= tools:
        sys.exit(__doc__)
    folder = Path(arguments[0]).resolve()

    if "fmusim" in arguments[1:]:
        bin_folder = install_fmusim(folder)
        append("GITHUB_PATH", str(bin_folder), f"fmusim: add {bin_folder} to PATH")
    if "vdmcheck2" in arguments[1:]:
        jar = install_vdmcheck2(folder)
        append(
            "GITHUB_ENV",
            f"CSFMU_VDMCHECK2_JAR={jar}",
            f"vdmcheck2: set CSFMU_VDMCHECK2_JAR={jar}",
        )


if __name__ == "__main__":
    main(sys.argv[1:])
