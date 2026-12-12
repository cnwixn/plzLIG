"""Run AutoDock Vina or smina from Python and read the poses back.

Both programs take PDBQT and write PDBQT, so one runner covers them; only the
binary name and a couple of flags differ.
"""

from __future__ import annotations

import os
import platform
import shutil
import stat
import subprocess
import sys
from pathlib import Path

from .pdbqt import Pose, read_poses

SUPPORTED_ENGINES = ("vina", "smina")
ENGINE_LABELS = {"vina": "AutoDock Vina", "smina": "smina"}
ENGINE_ENV_VAR = {"vina": "VINA_EXE", "smina": "SMINA_EXE"}
_PACKAGE_ROOT = Path(__file__).resolve().parent.parent


class DockingEngineNotFound(RuntimeError):
    """Raised when no binary for the requested engine can be located."""


class VinaNotFound(DockingEngineNotFound):
    """Kept for callers that only know about Vina."""


def _check_engine(engine: str) -> str:
    value = (engine or "vina").strip().lower()
    if value not in SUPPORTED_ENGINES:
        raise ValueError(f"engine must be one of {', '.join(SUPPORTED_ENGINES)}")
    return value


def platform_binary_names(engine: str = "vina") -> list[str]:
    """Names the bundled binary can have on this machine, best first."""
    engine = _check_engine(engine)
    if sys.platform.startswith("win"):
        return [f"{engine}.exe", f"{engine}_win.exe"]
    machine = platform.machine().lower()
    if sys.platform == "darwin":
        if machine in ("arm64", "aarch64"):
            return [engine, f"{engine}_mac_aarch64", f"{engine}_mac_x86_64"]
        return [engine, f"{engine}_mac_x86_64", f"{engine}_mac_aarch64"]
    if machine in ("aarch64", "arm64"):
        return [engine, f"{engine}_linux_aarch64", f"{engine}_linux_x86_64"]
    return [engine, f"{engine}_linux_x86_64", f"{engine}_linux_aarch64"]


def _make_executable(path: Path) -> None:
    """Bundled binaries lose their permission bits when checked out on POSIX."""
    if os.name != "posix":
        return
    try:
        mode = path.stat().st_mode
        if not mode & stat.S_IXUSR:
            path.chmod(mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    except OSError:
        pass


def find_engine(engine: str = "vina", explicit: str | Path | None = None) -> Path:
    """Locate a docking binary.

    Order: the path you pass, the engine's environment variable, a bundled
    binary under ``bin/`` (picked for this platform), then anything on ``PATH``.
    """
    engine = _check_engine(engine)
    names = platform_binary_names(engine)
    candidates: list[Path] = []
    if explicit:
        candidates.append(Path(explicit).expanduser())
    env_var = ENGINE_ENV_VAR[engine]
    if os.environ.get(env_var):
        candidates.append(Path(os.environ[env_var]).expanduser())
    for base in (Path.cwd(), _PACKAGE_ROOT):
        for name in names:
            candidates.append(base / "bin" / name)
        # A bundle folder holds the binary next to the DLLs it needs (Windows).
        for folder in (f"{engine}_win", f"{engine}_mac", f"{engine}_linux"):
            for name in names:
                candidates.append(base / "bin" / folder / name)
    for on_path in (shutil.which(engine), shutil.which(f"{engine}.exe")):
        if on_path:
            candidates.append(Path(on_path))

    for candidate in candidates:
        if candidate and candidate.is_file():
            _make_executable(candidate)
            return candidate.resolve()
    wanted = ", ".join(names)
    message = (
        f"{ENGINE_LABELS[engine]} was not found. Put a binary in bin/ (this "
        f"platform looks for {wanted}), or set {env_var} to its path."
    )
    if engine == "vina":
        raise VinaNotFound(message)
    raise DockingEngineNotFound(message)


def find_vina(explicit: str | Path | None = None) -> Path:
    return find_engine("vina", explicit)


def find_smina(explicit: str | Path | None = None) -> Path:
    return find_engine("smina", explicit)


def engine_version(engine: str = "vina", path: str | Path | None = None) -> str | None:
    """Return the version string of a docking binary, e.g. ``1.2.7`` or ``2020.12.10``."""
    try:
        exe = find_engine(engine, path)
    except DockingEngineNotFound:
        return None
    try:
        result = subprocess.run([str(exe), "--version"], capture_output=True,
                                text=True, timeout=60)
    except OSError:
        return None
    text = f"{result.stdout or ''} {result.stderr or ''}"
    for token in text.replace("\n", " ").split():
        trimmed = token.lstrip("vV")
        if trimmed[:1].isdigit() and trimmed.count(".") >= 1:
            return trimmed.rstrip(",;")
    return None


def vina_version(vina: str | Path | None = None) -> str | None:
    return engine_version("vina", vina)


def _command(
    exe: Path,
    receptor_path: Path,
    ligand_path: Path,
    out_path: Path,
    *,
    center,
    size,
    config,
    exhaustiveness: int,
    num_modes: int,
    seed: int | None,
    cpu: int,
    extra_args: list[str] | None,
) -> list[str]:
    command = [str(exe), "--receptor", str(receptor_path), "--ligand", str(ligand_path),
               "--out", str(out_path)]
    if config:
        command += ["--config", str(Path(config).expanduser().resolve())]
    elif center and size:
        command += ["--center_x", str(center[0]), "--center_y", str(center[1]),
                    "--center_z", str(center[2]),
                    "--size_x", str(size[0]), "--size_y", str(size[1]), "--size_z", str(size[2])]
    else:
        raise ValueError("Give either config= or both center= and size=.")
    command += ["--exhaustiveness", str(exhaustiveness), "--num_modes", str(num_modes)]
    if seed is not None:
        command += ["--seed", str(seed)]
    if cpu:
        command += ["--cpu", str(cpu)]
    if extra_args:
        command += list(extra_args)
    return command


def run_dock(
    engine: str,
    receptor: str | Path,
    ligand: str | Path,
    out: str | Path | None = None,
    *,
    center: tuple[float, float, float] | None = None,
    size: tuple[float, float, float] | None = None,
    config: str | Path | None = None,
    exhaustiveness: int = 32,
    num_modes: int = 9,
    seed: int | None = 42,
    cpu: int = 0,
    executable: str | Path | None = None,
    extra_args: list[str] | None = None,
) -> dict:
    """Dock ``ligand`` into ``receptor`` and return the parsed poses.

    Either give ``config`` (a config file with the box) or ``center`` and
    ``size``. Both structures must already be PDBQT.
    """
    engine = _check_engine(engine)
    receptor_path = Path(receptor).expanduser().resolve()
    ligand_path = Path(ligand).expanduser().resolve()
    for path in (receptor_path, ligand_path):
        if not path.is_file():
            raise FileNotFoundError(path)

    out_path = Path(out).expanduser().resolve() if out else ligand_path.with_name(
        f"{ligand_path.stem}_out.pdbqt")
    exe = find_engine(engine, executable)

    command = _command(
        exe, receptor_path, ligand_path, out_path,
        center=center, size=size, config=config, exhaustiveness=exhaustiveness,
        num_modes=num_modes, seed=seed, cpu=cpu, extra_args=extra_args,
    )

    # smina reads and writes PDBQT through OpenBabel, which needs its plugin and
    # data folders; the Windows bundle ships them next to the executable.
    env = os.environ.copy()
    if engine == "smina":
        bundle = exe.parent
        lib_dir = bundle / "openbabel" / "lib"
        data_dir = bundle / "openbabel" / "data"
        if lib_dir.is_dir():
            env["BABEL_LIBDIR"] = str(lib_dir)
        if data_dir.is_dir():
            env["BABEL_DATADIR"] = str(data_dir)

    completed = subprocess.run(command, capture_output=True, text=True, timeout=24 * 3600, env=env)
    log = (completed.stderr or "") + (completed.stdout or "")
    if completed.returncode != 0:
        raise RuntimeError(f"{ENGINE_LABELS[engine]} exited with {completed.returncode}:\n{log.strip()}")

    poses = read_poses(out_path) if out_path.is_file() else []
    return {
        "engine": engine,
        "out": out_path,
        "log": log,
        "poses": poses,
        "command": command,
        "version": engine_version(engine, exe),
    }


def run_vina(
    receptor: str | Path,
    ligand: str | Path,
    out: str | Path | None = None,
    *,
    center: tuple[float, float, float] | None = None,
    size: tuple[float, float, float] | None = None,
    config: str | Path | None = None,
    exhaustiveness: int = 32,
    num_modes: int = 9,
    seed: int | None = 42,
    cpu: int = 0,
    vina: str | Path | None = None,
    extra_args: list[str] | None = None,
) -> dict:
    return run_dock(
        "vina", receptor, ligand, out, center=center, size=size, config=config,
        exhaustiveness=exhaustiveness, num_modes=num_modes, seed=seed, cpu=cpu,
        executable=vina, extra_args=extra_args,
    )


def run_smina(
    receptor: str | Path,
    ligand: str | Path,
    out: str | Path | None = None,
    *,
    center: tuple[float, float, float] | None = None,
    size: tuple[float, float, float] | None = None,
    config: str | Path | None = None,
    exhaustiveness: int = 32,
    num_modes: int = 9,
    seed: int | None = 42,
    cpu: int = 0,
    smina: str | Path | None = None,
    extra_args: list[str] | None = None,
) -> dict:
    return run_dock(
        "smina", receptor, ligand, out, center=center, size=size, config=config,
        exhaustiveness=exhaustiveness, num_modes=num_modes, seed=seed, cpu=cpu,
        executable=smina, extra_args=extra_args,
    )
