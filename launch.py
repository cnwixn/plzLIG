#!/usr/bin/env python3
"""One-click launcher: build the private environment, then open the docking page.

Works the same way on Windows, macOS and Linux:

    python launch.py                 # first run installs numpy, RDKit, Meeko, gemmi
    python launch.py --port 9000     # another port
    python launch.py --receptor my.pdb --poses my_out.pdbqt

start.bat / start.sh / start.command beside this file call it, so a double-click
(Windows, macOS) or ./start.sh (Linux) is enough.
"""

from __future__ import annotations

import argparse
import os
import platform
import shutil
import socket
import subprocess
import sys
import urllib.error
import urllib.request
import venv
import webbrowser
from pathlib import Path

HERE = Path(__file__).resolve().parent
VENV_DIR = HERE / ".venv"
REQUIREMENTS = HERE / "requirements.txt"
WHEELS = HERE / "wheels"
MARKER = VENV_DIR / ".deps-installed"
MIN_PYTHON = (3, 8)

EXAMPLE = {
    "receptor": HERE / "examples" / "1iep" / "receptor.pdbqt",
    "poses": HERE / "examples" / "1iep" / "vina_out.pdbqt",
    "crystal": HERE / "examples" / "1iep" / "ligand.pdbqt",
}


def venv_python() -> Path:
    if os.name == "nt":
        return VENV_DIR / "Scripts" / "python.exe"
    return VENV_DIR / "bin" / "python"


def run(command: list[str], **kwargs) -> int:
    print("+", " ".join(str(part) for part in command), flush=True)
    return subprocess.call([str(part) for part in command], **kwargs)


def dependencies_ready(python: str) -> bool:
    probe = [python, "-c", "import numpy, rdkit, meeko, gemmi"]
    return subprocess.call(probe, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL) == 0


def pip_ready(python: str) -> bool:
    return subprocess.call(
        [python, "-m", "pip", "--version"],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
    ) == 0


def venv_error(detail: str) -> SystemExit:
    return SystemExit(
        f"{detail}\n"
        "On Debian/Ubuntu, install the venv package for your Python "
        "(e.g. sudo apt install python3-venv), then run this launcher again. "
        "Use --reinstall if the private environment still needs rebuilding."
    )


def wheels_for_platform() -> "Path | None":
    """The offline wheel folder for this machine, when the repository ships one.

    Bundles are named wheels/<system>-<machine>-py<XY>, e.g. linux-x86_64-py38.
    """
    if not WHEELS.is_dir():
        return None
    system = {"win32": "win", "darwin": "darwin"}.get(sys.platform, sys.platform)
    machine = platform.machine().lower()
    aliases = {
        "amd64": ("x86_64", "amd64"),
        "x86_64": ("x86_64", "amd64"),
        "arm64": ("arm64", "aarch64"),
        "aarch64": ("aarch64", "arm64"),
    }.get(machine, (machine,))
    version = f"py{sys.version_info.major}{sys.version_info.minor}"
    for name in aliases:
        candidate = WHEELS / f"{system}-{name}-{version}"
        if candidate.is_dir() and any(candidate.glob("*.whl")):
            return candidate
    # an older layout: every wheel loose in wheels/
    if any(WHEELS.glob("*.whl")):
        return WHEELS
    return None


def ensure_environment(use_venv: bool, reinstall: bool) -> str:
    if not use_venv:
        if dependencies_ready(sys.executable):
            return sys.executable
        raise SystemExit(
            "numpy, RDKit, Meeko and gemmi are not installed for this Python.\n"
            "Install them with:  python -m pip install -r requirements.txt\n"
            "or run without --no-venv to have this launcher build a private environment."
        )

    if reinstall or not VENV_DIR.exists():
        if subprocess.call(
            [sys.executable, "-m", "ensurepip", "--version"],
            stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
        ) != 0:
            raise venv_error("This Python cannot bootstrap pip (ensurepip is unavailable).")
        if reinstall and VENV_DIR.exists():
            print(f"Removing {VENV_DIR} ...")
            try:
                shutil.rmtree(VENV_DIR)
            except OSError as exc:
                raise SystemExit(f"Could not remove the private environment: {exc}") from None
        print(f"Creating a private environment in {VENV_DIR} ...")
        try:
            VENV_DIR.mkdir()
        except OSError as exc:
            raise SystemExit(f"Could not make the private environment directory: {exc}") from None
        try:
            venv.EnvBuilder(with_pip=True, clear=False).create(VENV_DIR)
        except (OSError, subprocess.CalledProcessError) as exc:
            shutil.rmtree(VENV_DIR, ignore_errors=True)
            raise venv_error(f"Could not create the private environment:\n{exc}") from None

    python = str(venv_python())
    if not Path(python).exists():
        raise venv_error(f"The private environment is incomplete: {python} is missing.")

    # Installing again when the environment already works only costs time, and on a
    # machine without a network it would fail outright, so the imports decide.
    if dependencies_ready(python):
        MARKER.write_text("installed\n", encoding="utf-8")
        return python

    if not pip_ready(python):
        print(f"Repairing pip in {VENV_DIR} ...")
        if run([python, "-m", "ensurepip", "--upgrade", "--default-pip"]) != 0 or not pip_ready(python):
            raise venv_error("The private environment is missing pip, and ensurepip could not repair it.")

    # No pip self-upgrade and no cache: the upgrade step is what tends to hang
    # behind a proxy, and the cache can carry a stale lock. cwd is the repository
    # root because requirements.txt points at the bundled Meeko wheel by a
    # relative path.
    bundle = wheels_for_platform()
    if bundle is not None:
        print(f"Installing from the offline wheel folder {bundle} ...")
        code = run([
            python, "-m", "pip", "install", "--disable-pip-version-check", "--no-input",
            "--no-cache-dir", "--no-index", "--find-links", str(bundle), "-r", str(REQUIREMENTS),
        ], cwd=HERE)
    else:
        if sys.version_info < (3, 9):
            print(
                f"Python {sys.version_info.major}.{sys.version_info.minor} has no wheel folder "
                f"for this machine in {WHEELS}\\n"
                "Only the bundled bundles install without a newer Python; without one this "
                "needs a network connection and a Python 3.9 or newer."
            )
        code = run([
            python, "-m", "pip", "install", "--disable-pip-version-check", "--no-input",
            "--no-cache-dir", "-r", str(REQUIREMENTS),
        ], cwd=HERE)

    if code != 0 or not dependencies_ready(python):
        raise SystemExit(
            "Installing the dependencies failed.\n"
            f"Check the network, or put the wheel files in {WHEELS / '<system>-<machine>-py<XY>'}\n"
            "and run this launcher again - it installs from there."
        )

    MARKER.write_text("installed\n", encoding="utf-8")
    return python


def port_busy(host: str, port: int) -> bool:
    with socket.socket() as probe:
        probe.settimeout(0.5)
        return probe.connect_ex((host, port)) == 0


def already_serving(host: str, port: int) -> bool:
    """True when the page answers on this port (a second double-click)."""
    try:
        with urllib.request.urlopen(f"http://{host}:{port}/api/engines", timeout=3) as answer:
            return b"engines" in answer.read()
    except (urllib.error.URLError, OSError):
        return False


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Start the ligand docking page.")
    parser.add_argument("--host", default="127.0.0.1", help="interface to bind (default: 127.0.0.1)")
    parser.add_argument("--port", default="8766", help="port to listen on (default: 8766)")
    parser.add_argument("--receptor", help="receptor .pdb / .pdbqt to show (default: examples/1iep)")
    parser.add_argument("--poses", help="poses to show first (default: examples/1iep/vina_out.pdbqt)")
    parser.add_argument("--crystal", help="reference ligand for the RMSD badge")
    parser.add_argument("--empty", action="store_true", help="start without demo data")
    parser.add_argument("--no-open", action="store_true", help="do not open the browser")
    parser.add_argument("--reinstall", action="store_true", help="rebuild the private environment")
    parser.add_argument("--no-venv", action="store_true", help="use the running Python, no private environment")
    args = parser.parse_args(argv)

    if sys.version_info < MIN_PYTHON:
        raise SystemExit(
            f"Python {MIN_PYTHON[0]}.{MIN_PYTHON[1]} or newer is required; this is "
            f"{sys.version_info.major}.{sys.version_info.minor}."
        )

    python = ensure_environment(use_venv=not args.no_venv, reinstall=args.reinstall)

    host, port = str(args.host), int(args.port)
    if port_busy(host, port):
        url = f"http://{host}:{port}/"
        if already_serving(host, port):
            print(f"The page is already running at {url}")
            if not args.no_open:
                print("Opening it in your browser.")
                webbrowser.open(url)
            return 0
        print(f"Port {port} is taken by another program.")
        print(f"Stop that program, or start on another port:  python launch.py --port {port + 1}")
        return 1

    # The server runs with cwd set to this folder, so turn any relative path the
    # user typed into an absolute one before handing it over.
    def given(value: "str | None") -> "str | None":
        if not value:
            return None
        path = Path(value).expanduser().resolve()
        if not path.is_file():
            raise SystemExit(f"No such file: {value}  (looked in {path})")
        return str(path)

    receptor, poses, crystal = given(args.receptor), given(args.poses), given(args.crystal)
    if args.empty and (receptor or poses or crystal):
        raise SystemExit("--empty cannot be combined with structure files.")
    if bool(receptor) != bool(poses):
        raise SystemExit("Supply both --receptor and --poses.")
    if not receptor and not args.empty and all(EXAMPLE[k].is_file() for k in ("receptor", "poses")):
        receptor, poses = str(EXAMPLE["receptor"]), str(EXAMPLE["poses"])
        if not crystal and EXAMPLE["crystal"].is_file():
            crystal = str(EXAMPLE["crystal"])
    if crystal and not poses:
        raise SystemExit("A reference requires a receptor and poses.")

    command = [python, "-m", "ligand_docking", "serve",
               "--host", str(args.host), "--port", str(args.port)]
    if receptor:
        command += ["--receptor", receptor, "--poses", poses]
    if crystal:
        command += ["--crystal", crystal]
    if not args.no_open:
        command.append("--open")

    print()
    print(f"Serving the page at http://{args.host}:{args.port}/   (Ctrl+C stops it)")
    print()
    try:
        return run(command, cwd=HERE)
    except KeyboardInterrupt:
        print("\nStopped.")
        return 0


if __name__ == "__main__":
    raise SystemExit(main())
