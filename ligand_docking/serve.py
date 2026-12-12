"""Serve the viewer locally, keep docking projects and let the page run docks.

A static HTML file cannot start a docking run, so this module serves the page
from a loopback HTTP server: the Run button posts the structures to ``/api/dock``,
which prepares them, runs Vina or smina, saves the result as a project folder and
sends the poses back. ``/api/projects`` lists what was saved so old runs can be
reopened, and ``/api/build3d`` turns a drawing or a SMILES string into a 3D
structure with RDKit for the structure builder tab.
"""

from __future__ import annotations

import base64
import io
import json
import math
import os
import re
import shutil
import threading
import time
import uuid
import webbrowser
import zipfile
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from . import chem
from .dock import (
    DockingEngineNotFound,
    ENGINE_LABELS,
    SUPPORTED_ENGINES,
    VinaNotFound,
    engine_version,
    find_engine,
    run_dock,
)
from .pdbqt import Pose, parse_pdb_poses, parse_vina_out, pdbqt_to_pdb
from .prep import (LIGAND_SUFFIXES, RECEPTOR_SUFFIXES, SMILES_SUFFIXES,
                   PrepError, prepare_ligand, prepare_receptor)
from .report import ASSETS, render_html

LOCK = threading.Lock()
VIEWER_FORMATS = ("pdb", "cif", "sdf", "mol2")
DERIVED_CIF = re.compile(r"cif/(?:receptor|ligand|poses/pose_\d+|complexes/complex_\d+)\.cif")

_CONTENT_TYPES = {
    ".js": "application/javascript; charset=utf-8",
    ".mjs": "application/javascript; charset=utf-8",
    ".css": "text/css; charset=utf-8",
    ".html": "text/html; charset=utf-8",
    ".gif": "image/gif",
    ".png": "image/png",
    ".jpg": "image/jpeg",
    ".svg": "image/svg+xml",
    ".wasm": "application/wasm",
    ".txt": "text/plain; charset=utf-8",
    ".json": "application/json; charset=utf-8",
    ".map": "application/json; charset=utf-8",
    ".woff": "font/woff",
    ".woff2": "font/woff2",
}


def _numbers(values, name: str) -> tuple[float, float, float]:
    if not isinstance(values, (list, tuple)) or any(isinstance(v, bool) for v in values):
        raise ValueError(f"{name} must be three numbers.")
    try:
        triple = tuple(float(v) for v in values)
    except (TypeError, ValueError, OverflowError):
        raise ValueError(f"{name} must be three numbers.") from None
    if len(triple) != 3 or not all(map(math.isfinite, triple)):
        raise ValueError(f"{name} must be three numbers.")
    return triple  # type: ignore[return-value]


def _positive_int(value, label):
    if isinstance(value, str) and value.strip().isdecimal():
        value = int(value)
    if type(value) is not int or value < 1:
        raise ValueError(f"{label} must be a positive integer.")
    return value


def _object(data):
    def invalid(number):
        raise ValueError(f"Invalid number: {number}")

    def finite(number):
        value = float(number)
        return value if math.isfinite(value) else invalid(number)

    obj = json.loads(data, parse_constant=invalid, parse_float=finite)
    if not isinstance(obj, dict):
        raise ValueError("Expected a JSON object.")
    return obj


def _upload(folder, role, body, allowed):
    name = body.get(role + "_name") or role + ".pdbqt"
    encoded = body[role + "_b64"]
    if not isinstance(name, str) or not isinstance(encoded, str):
        raise ValueError(f"Invalid {role} upload.")
    suffix = Path(name).suffix.lower()
    if suffix not in allowed:
        raise ValueError(f"Unsupported {role} file type.")
    target = folder / ("input-" + role + suffix)
    target.write_bytes(base64.b64decode(encoded, validate=True))
    return target


def _safe_name(name: str) -> str:
    keep = "".join(ch if ch.isalnum() or ch in "-_. " else "_" for ch in name).strip()
    return keep[:60].rstrip(" .") or "docking"


def _example_projects(root: Path):
    """Expose the bundled results without copying them into a user's projects."""
    for code in ("1iep", "1s63"):
        folder = root / code
        required = ("receptor.pdbqt", "ligand.pdbqt", "vina_out.pdbqt", "receptor.box.txt")
        if folder.is_symlink() or any((folder / f).is_symlink() or not (folder / f).is_file()
                                      for f in required):
            continue
        try:
            lines = (folder / "receptor.box.txt").read_text(encoding="utf-8-sig").splitlines()
            box = {key.strip(): value.strip() for key, _, value in
                   (line.partition("=") for line in lines)}
            center = _numbers([box["center_" + axis] for axis in "xyz"], "center")
            size = _numbers([box["size_" + axis] for axis in "xyz"], "size")
            poses = parse_vina_out((folder / "vina_out.pdbqt").read_text(encoding="utf-8"))
        except (KeyError, OSError, ValueError):
            continue
        if not poses:
            continue
        yield folder, {
            "id": "example-" + code,
            "name": code.upper(),
            "example": True,
            "created": "",
            "engine": "vina",
            "engine_label": ENGINE_LABELS["vina"],
            "center": list(center),
            "size": list(size),
            "poses": [{"mode": p.mode, "affinity": p.affinity, "rmsd_lb": p.rmsd_lb,
                       "rmsd_ub": p.rmsd_ub} for p in poses],
        }


class DockingServer(ThreadingHTTPServer):
    """A plain server, except that Windows must refuse a port that is taken.

    Windows reads SO_REUSEADDR as "bind anyway", so two copies of the page could
    listen on the same port and steal each other's connections.
    """

    allow_reuse_address = os.name != "nt"
    daemon_threads = True


class DockingHandler(BaseHTTPRequestHandler):
    server_version = "LigandDocking/0.3"
    page: dict = {}
    projects_root: Path = Path("./projects")
    work_root: Path = Path("./.ligand-docking-tmp")
    engine_paths: dict = {}
    examples: tuple = ()

    def log_message(self, fmt, *args):
        pass

    # ---------------------------------------------------------------- helpers
    def _send(self, code: int, body: bytes, content_type: str):
        self.send_response(code)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        if self.command != "HEAD":
            self.wfile.write(body)

    def _json(self, code: int, payload: dict) -> None:
        self._send(code, json.dumps(payload).encode("utf-8"), "application/json; charset=utf-8")

    def _read_json(self) -> dict:
        try:
            length = int(self.headers.get("Content-Length") or 0)
        except ValueError:
            length = 0
        if length <= 0 or length > 64 * 1024 * 1024:
            raise ValueError("bad request size")
        return _object(self.rfile.read(length).decode("utf-8"))

    # ------------------------------------------------------------------ routes
    def do_GET(self):  # noqa: N802
        parsed = urlparse(self.path)
        route = parsed.path

        if route in ("/", "/index.html"):
            self._send(200, render_html(self.page).encode("utf-8"), "text/html; charset=utf-8")
            return

        if route == "/api/projects":
            self._json(200, {"ok": True, "projects": self._list_projects()})
            return

        if route == "/api/engines":
            self._json(200, {"ok": True, "engines": self._engines()})
            return

        if route == "/api/project":
            project_id = (parse_qs(parsed.query).get("id") or [""])[0]
            try:
                self._json(200, {"ok": True, **self._load_project(project_id)})
            except (FileNotFoundError, ValueError) as exc:
                self._json(404, {"ok": False, "error": str(exc)})
            return

        if route == "/api/project_file":
            query = parse_qs(parsed.query)
            project_id = (query.get("id") or [""])[0]
            wanted = (query.get("name") or [""])[0]
            allowed = {"receptor.pdbqt", "ligand.pdbqt", "poses.pdbqt"}
            if wanted not in allowed:
                self._json(400, {"ok": False, "error": "unknown file"})
                return
            try:
                path = self._project_file(project_id, wanted)
            except (FileNotFoundError, ValueError) as exc:
                self._json(404, {"ok": False, "error": str(exc)})
                return
            self._send(200, path.read_bytes(), "chemical/x-pdbqt; charset=utf-8")
            return

        if route == "/api/export":
            project_id = (parse_qs(parsed.query).get("id") or [""])[0]
            try:
                payload = self._export_zip(project_id)
            except (FileNotFoundError, ValueError) as exc:
                self._json(404, {"ok": False, "error": str(exc)})
                return
            self._send(200, payload, "application/zip")
            return

        name = route.lstrip("/")
        if name in ("ngl.js", "parser.js"):
            self._send(200, (ASSETS / name).read_bytes(), "application/javascript; charset=utf-8")
            return

        for prefix in ("jsme/", "ketcher/"):
            if route.startswith("/" + prefix):
                target = (ASSETS / route.lstrip("/")).resolve()
                if ASSETS not in target.parents or not target.is_file():
                    self._json(404, {"ok": False, "error": "not found"})
                    return
                self._send(200, target.read_bytes(),
                           _CONTENT_TYPES.get(target.suffix.lower(), "application/octet-stream"))
                return

        self._json(404, {"ok": False, "error": "not found"})

    def do_POST(self):  # noqa: N802
        route = urlparse(self.path).path
        handlers = {
            "/api/dock": self._handle_dock,
            "/api/build3d": self._handle_build3d,
            "/api/warmup": self._handle_warmup,
            "/api/shutdown": self._handle_shutdown,
            "/api/import_results": self._handle_import_results,
            "/api/export_results": self._handle_export_results,
        }
        handler = handlers.get(route)
        if handler is None:
            self._json(404, {"ok": False, "error": "not found"})
            return
        # The page talks to this server from the same origin. Refusing other
        # origins keeps a random website from driving a docking run or the Quit
        # button through the browser.
        origin = self.headers.get("Origin")
        if origin and urlparse(origin).netloc != (self.headers.get("Host") or ""):
            self._json(403, {"ok": False, "error": "cross-origin request refused"})
            return
        try:
            body = self._read_json()
        except Exception as exc:  # noqa: BLE001
            self._json(400, {"ok": False, "error": f"bad JSON: {exc}"})
            return
        try:
            result = handler(body)
        except (ValueError, chem.ChemError) as exc:
            self._json(400, {"ok": False, "error": str(exc)})
            return
        except VinaNotFound as exc:
            self._json(500, {"ok": False, "error": str(exc)})
            return
        except Exception as exc:  # noqa: BLE001
            self._json(500, {"ok": False, "error": f"{type(exc).__name__}: {exc}"})
            return
        if isinstance(result, bytes):
            self._send(200, result, "application/zip")
        else:
            self._json(200, result)

    # ------------------------------------------------------------------- logic
    def _handle_dock(self, body: dict) -> dict:
        return self._dock(body)

    def _handle_warmup(self, body: dict) -> dict:
        return {"ok": True, "rdkit": chem.warm_up()}

    def _handle_shutdown(self, body: dict) -> dict:
        """The Quit button: answer first, then stop serving so the process ends."""
        threading.Timer(0.4, self.server.shutdown).start()
        return {"ok": True, "stopped": True}

    # ---------------------------------------------------------- results round trip
    def _projects(self):
        yield from self.examples
        if not self.projects_root.is_dir():
            return
        for folder in sorted(self.projects_root.iterdir(), reverse=True):
            path = folder / "project.json"
            if folder.is_symlink() or path.is_symlink() or not path.is_file():
                continue
            try:
                meta = _object(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                continue
            key = meta.get("id")
            if isinstance(key, str) and key and not key.startswith("example-") and folder.name.startswith(key + "-"):
                meta.pop("example", None)
                yield folder, meta

    def _find_project(self, project_id: str) -> tuple[Path, dict]:
        if not project_id:
            raise ValueError("missing project id")
        for folder, meta in self._projects():
            if meta["id"] == project_id:
                return folder, meta
        raise FileNotFoundError(f"project {project_id} not found")

    @staticmethod
    def _result_path(folder: Path, meta: dict, name: str) -> Path:
        if name not in ("receptor.pdbqt", "ligand.pdbqt", "poses.pdbqt"):
            raise ValueError("Unknown project file.")
        if meta.get("example") and name == "poses.pdbqt":
            name = "vina_out.pdbqt"
        path = folder / name
        if not path.is_file() or path.is_symlink():
            raise FileNotFoundError(f"{name} is not in this project")
        return path

    def _export_zip(self, project_id: str) -> bytes:
        """One zip that can be imported back: the project files plus a readable copy."""
        folder, meta = self._find_project(project_id)
        scores = ["mode,affinity_kcal_per_mol,rmsd_lower_bound_A,rmsd_upper_bound_A"]
        for pose in meta.get("poses", []):
            scores.append(",".join("" if pose.get(key) is None else (
                str(pose[key]) if key == "mode" else f"{pose[key]:.3f}")
                for key in ("mode", "affinity", "rmsd_lb", "rmsd_ub")))
        readme = "\n".join([
            f"Docking result: {meta.get('name')}",
            f"engine: {meta.get('engine_label')} {meta.get('engine_version') or ''}".strip(),
            f"created: {meta.get('created')}",
            "",
            "project.json  everything this run recorded (engine, box, scores)",
            "receptor.pdbqt, ligand.pdbqt, poses.pdbqt  the inputs and the output",
            "scores.csv    the same scores as a table",
            "cif/          receptor and input ligand coordinates in mmCIF",
            "cif/poses/    one ligand per score row, numbered from 001",
            "cif/complexes/ receptor with each corresponding pose",
            "",
            "Drop this zip on the Docking tab to open it again, unchanged.",
            "",
        ])
        buffer = io.BytesIO()
        with zipfile.ZipFile(buffer, "w") as archive:
            archive.writestr("project.json", json.dumps(meta, indent=2))
            for name in ("receptor.pdbqt", "ligand.pdbqt", "poses.pdbqt"):
                try:
                    path = self._result_path(folder, meta, name)
                except FileNotFoundError:
                    continue
                archive.write(path, name)
            archive.writestr("scores.csv", "\n".join(scores) + "\n")
            archive.writestr("README.txt", readme)
        return self._with_cifs(buffer.getvalue())

    def _handle_export_results(self, body: dict) -> bytes:
        raw = body.get("file_b64")
        if not isinstance(raw, str) or not raw:
            raise ValueError("Choose a results ZIP.")
        return self._with_cifs(base64.b64decode(raw, validate=True))

    def _with_cifs(self, data: bytes) -> bytes:
        """Rebuild the derived CIF directory, including for older imported archives."""
        from .cif_export import cif_files

        output = io.BytesIO()
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as source, \
                    zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED) as destination:
                result = self._results_from_zip(source)
                total = 0
                for entry in source.infolist():
                    path = Path(entry.filename)
                    if entry.is_dir() or DERIVED_CIF.fullmatch(entry.filename):
                        continue
                    if path.anchor or ".." in path.parts or "\\" in entry.filename:
                        raise ValueError("Invalid results ZIP path.")
                    total += entry.file_size
                    if total > 128 * 1024 * 1024:
                        raise ValueError("Uncompressed archive exceeds 128 MiB.")
                    destination.writestr(entry.filename, source.read(entry))
                receptor = {"text": result["receptor_pdb"], "ext": result["receptor_ext"]}
                ligand = base64.b64decode(result["files"].get("ligand.pdbqt", "")).decode("utf-8", "replace")
                for name, text in cif_files(receptor, result["poses"], ligand):
                    destination.writestr(name, text)
        except (zipfile.BadZipFile, RuntimeError, EOFError, ImportError) as exc:
            raise ValueError(f"Could not export CIF files: {exc}") from None
        return output.getvalue()

    def _handle_import_results(self, body: dict) -> dict:
        raw = body.get("file_b64")
        if not isinstance(raw, str) or not raw:
            raise ValueError("Choose a results zip.")
        data = base64.b64decode(raw, validate=True)
        try:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                return self._results_from_zip(archive)
        except (zipfile.BadZipFile, RuntimeError, EOFError):
            raise ValueError("Cannot read this results zip.") from None

    def _results_from_zip(self, archive: zipfile.ZipFile) -> dict:
        expected = {"project.json", "summary.json", "ligand.pdbqt"}
        expected.update(f"{key}.{ext}" for key in ("poses", "receptor")
                        for ext in (*VIEWER_FORMATS, "pdbqt"))
        names = {}
        total = 0
        for entry in archive.infolist():
            name = Path(entry.filename).name
            if entry.is_dir() or name not in expected or DERIVED_CIF.fullmatch(entry.filename):
                continue
            if name in names:
                raise ValueError(f"Ambiguous results zip: duplicate {name}.")
            total += entry.file_size
            if total > 64 * 1024 * 1024:
                raise ValueError("Uncompressed result files exceed 64 MiB.")
            names[name] = entry
        pose_ext = next((ext for ext in VIEWER_FORMATS if f"poses.{ext}" in names), "pdb")
        pose_file = f"poses.{pose_ext}"
        if "project.json" not in names and "poses.pdbqt" not in names and pose_file not in names:
            raise ValueError("This zip has no project.json and no poses; it is not a results file.")

        meta = _object(archive.read(names["project.json"])) if "project.json" in names else {}
        summary = _object(archive.read(names["summary.json"])) if "summary.json" in names else {}
        box = summary.get("box") or {}
        scores = summary.get("scores", [])
        if not isinstance(box, dict) or not isinstance(scores, list):
            raise ValueError("Invalid box or scores in summary.json.")
        for score in scores:
            if not isinstance(score, dict):
                raise ValueError("Invalid score in summary.json.")
            for key in ("affinity", "rmsd_lb", "rmsd_ub"):
                value = score.get(key)
                if value is not None and (type(value) not in (int, float) or abs(value) > 1e308):
                    raise ValueError(f"Invalid {key} in summary.json.")

        poses = []
        if "poses.pdbqt" in names:
            text = archive.read(names["poses.pdbqt"]).decode("utf-8", "ignore")
            poses = parse_vina_out(text)
            pose_ext = "pdb"
        elif pose_file in names:
            text = archive.read(names[pose_file]).decode("utf-8", "ignore")
            if pose_ext == "pdb":
                poses = parse_pdb_poses(text)
            elif text.strip():
                poses = [Pose(1, None, None, None, text)]
            for pose, score in zip(poses, scores):
                pose.affinity = score.get("affinity")
                pose.rmsd_lb = score.get("rmsd_lb")
                pose.rmsd_ub = score.get("rmsd_ub")
        if not poses:
            raise ValueError("No poses could be read from that zip.")

        receptor_text = ""
        receptor_ext = "pdb"
        if "receptor.pdbqt" in names:
            receptor_text = pdbqt_to_pdb(
                archive.read(names["receptor.pdbqt"]).decode("utf-8", "ignore"))
        else:
            receptor_ext = next((ext for ext in VIEWER_FORMATS if f"receptor.{ext}" in names), "pdb")
            receptor_file = f"receptor.{receptor_ext}"
            if receptor_file in names:
                receptor_text = archive.read(names[receptor_file]).decode("utf-8", "ignore")

        files = {}
        for name in ("receptor.pdbqt", "ligand.pdbqt"):
            if name in names:
                files[name] = base64.b64encode(archive.read(names[name])).decode()

        engine_name = str(meta.get("engine") or summary.get("engine") or "").strip().lower()
        engine = engine_name if engine_name in SUPPORTED_ENGINES else "vina"
        project = {
            "id": meta.get("id") or "imported",
            "name": meta.get("name") or summary.get("project") or "imported result",
            "created": meta.get("created") or time.strftime("%Y-%m-%d %H:%M:%S"),
            "engine": engine,
            "engine_label": meta.get("engine_label") or summary.get("engine") or ENGINE_LABELS[engine],
            "engine_version": meta.get("engine_version") or summary.get("engine_version"),
            "center": meta.get("center") or box.get("centre"),
            "size": meta.get("size") or box.get("size"),
            "exhaustiveness": meta.get("exhaustiveness"),
            "num_modes": meta.get("num_modes"),
            "poses": [{"mode": pose.mode, "affinity": pose.affinity,
                       "rmsd_lb": pose.rmsd_lb, "rmsd_ub": pose.rmsd_ub} for pose in poses],
        }
        return {
            "ok": True,
            "project": project,
            "receptor_pdb": receptor_text,
            "receptor_ext": receptor_ext,
            "poses": [{**pose.as_dict(), "ext": pose_ext} for pose in poses],
            "files": files,
        }

    def _handle_build3d(self, body: dict) -> dict:
        request: dict = {
            "smiles": body.get("smiles"),
            "inchi": body.get("inchi"),
            "molblock": body.get("molblock"),
            "text": body.get("text"),
            "filename": body.get("file_name") or "",
        }
        if body.get("file_b64"):
            raw = base64.b64decode(body["file_b64"])
            request["text"] = raw.decode("utf-8", errors="ignore")
            request["filename"] = body.get("file_name") or ""
        if not any(request.get(key) for key in ("smiles", "inchi", "molblock", "text")):
            raise ValueError("Give a SMILES/InChI string, a drawing or a structure file.")
        return {"ok": True, **chem.build(**request)}

    def _engines(self) -> list[dict]:
        engines = []
        for engine in SUPPORTED_ENGINES:
            explicit = self.engine_paths.get(engine)
            try:
                path = find_engine(engine, explicit)
                available = True
                resolved = str(path)
            except DockingEngineNotFound:
                available = False
                resolved = None
            engines.append({
                "id": engine,
                "label": ENGINE_LABELS[engine],
                "available": available,
                "path": resolved,
                "version": engine_version(engine, explicit) if available else None,
            })
        return engines

    def _dock(self, body: dict) -> dict:
        engine = str(body.get("engine") or "vina").strip().lower()
        if engine not in SUPPORTED_ENGINES:
            raise ValueError(f"engine must be one of {', '.join(SUPPORTED_ENGINES)}")
        receptor_b64 = body.get("receptor_b64")
        ligand_b64 = body.get("ligand_b64")
        if not receptor_b64 or not ligand_b64:
            raise ValueError("Both a receptor and a ligand are required.")
        center = _numbers(body.get("center"), "centre")
        size = _numbers(body.get("size"), "size")
        if any(value <= 0 for value in size):
            raise ValueError("The box size must be positive.")
        exhaustiveness = _positive_int(body.get("exhaustiveness", 8), "effort")
        num_modes = _positive_int(body.get("num_modes", 9), "poses")
        name = _safe_name(str(body.get("project_name") or ""))

        run_dir = self.work_root / f"run-{uuid.uuid4().hex[:10]}"
        run_dir.mkdir(parents=True, exist_ok=True)
        try:
            receptor_raw = _upload(run_dir, "receptor", body, RECEPTOR_SUFFIXES | {".pdbqt"})
            ligand_raw = _upload(run_dir, "ligand", body,
                                 LIGAND_SUFFIXES | SMILES_SUFFIXES | {".pdb", ".pdbqt"})

            try:
                receptor = prepare_receptor(receptor_raw, run_dir / "receptor.pdbqt")["pdbqt"]
                ligand = prepare_ligand(ligand_raw, run_dir / "ligand.pdbqt")["pdbqt"]
            except PrepError as exc:
                raise ValueError(str(exc)) from None

            with LOCK:
                outcome = run_dock(engine, receptor, ligand, run_dir / "out.pdbqt",
                                   center=center, size=size, exhaustiveness=exhaustiveness,
                                   num_modes=num_modes, executable=self.engine_paths.get(engine))

            poses = outcome["poses"]
            if not poses:
                raise ValueError(f"{ENGINE_LABELS[engine]} produced no poses; check the box and the inputs.")

            version = outcome.get("version")
            project = self._save_project(name, receptor, ligand, run_dir, poses, center, size,
                                         exhaustiveness, num_modes, engine, version)
            return {
                "ok": True,
                "engine": engine,
                "engine_label": ENGINE_LABELS[engine],
                "engine_version": version,
                "project": project,
                "ligand_name": Path(body.get("ligand_name") or "ligand.pdbqt").name,
                "receptor_pdb": pdbqt_to_pdb(receptor.read_text(encoding="utf-8", errors="ignore")),
                "poses": [pose.as_dict() for pose in poses],
                "log": outcome["log"][-4000:],
            }
        finally:
            # the project folder holds everything worth keeping, so the scratch
            # copy does not need to stay behind
            shutil.rmtree(run_dir, ignore_errors=True)

    def _save_project(self, name: str, receptor: Path, ligand: Path, run_dir: Path,
                      poses, center, size, exhaustiveness, num_modes,
                      engine: str = "vina", version: str | None = None) -> dict:
        stamp = time.strftime("%Y%m%d-%H%M%S")
        project_id = f"{stamp}-{uuid.uuid4().hex[:6]}"
        folder = self.projects_root / f"{project_id}-{name}"
        folder.mkdir(parents=True, exist_ok=False)
        for source, target in ((receptor, "receptor.pdbqt"), (ligand, "ligand.pdbqt"),
                               (run_dir / "out.pdbqt", "poses.pdbqt")):
            if source.is_file():
                shutil.copy2(source, folder / target)
        meta = {
            "id": project_id,
            "name": name,
            "created": time.strftime("%Y-%m-%d %H:%M:%S"),
            "engine": engine,
            "engine_label": ENGINE_LABELS.get(engine, engine),
            "engine_version": version,
            "center": list(center),
            "size": list(size),
            "exhaustiveness": exhaustiveness,
            "num_modes": num_modes,
            "poses": [{"mode": pose.mode, "affinity": pose.affinity,
                       "rmsd_lb": pose.rmsd_lb, "rmsd_ub": pose.rmsd_ub} for pose in poses],
        }
        (folder / "project.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
        return meta

    def _list_projects(self) -> list[dict]:
        return [meta for _, meta in self._projects()]

    def _project_file(self, project_id: str, name: str) -> Path:
        folder, meta = self._find_project(project_id)
        return self._result_path(folder, meta, name)

    def _load_project(self, project_id: str) -> dict:
        folder, meta = self._find_project(project_id)
        receptor = self._result_path(folder, meta, "receptor.pdbqt")
        output = self._result_path(folder, meta, "poses.pdbqt")
        poses = parse_vina_out(output.read_text(encoding="utf-8", errors="ignore"))
        if not poses:
            raise ValueError("No readable poses in this project.")
        return {
            "project": meta,
            "paths": _input_paths(folder),
            "receptor_pdb": pdbqt_to_pdb(receptor.read_text(encoding="utf-8", errors="ignore")),
            "poses": [pose.as_dict() for pose in poses],
        }


def _input_paths(folder):
    """Display only. Never put machine-specific paths in saved project metadata."""
    return {name: str(folder / name) for name in ("receptor.pdbqt", "ligand.pdbqt")}


def run_server(page: dict, *, host: str = "127.0.0.1", port: int = 8766,
               vina: str | None = None, smina: str | None = None,
               open_browser: bool = False,
               workdir: str | Path | None = None,
               projects: str | Path | None = None) -> None:
    # Docking engines are separate processes and must be able to write here, so
    # the work folder lives somewhere ordinary rather than the system temp folder
    work_root = Path(workdir).expanduser().resolve() if workdir else Path.cwd() / ".ligand-docking-tmp"
    work_root.mkdir(parents=True, exist_ok=True)
    projects_root = Path(projects).expanduser().resolve() if projects else Path.cwd() / "projects"
    projects_root.mkdir(parents=True, exist_ok=True)

    DockingHandler.page = page
    DockingHandler.work_root = work_root
    DockingHandler.projects_root = projects_root
    DockingHandler.examples = tuple(_example_projects(Path(__file__).resolve().parents[1] / "examples"))
    for folder, project in DockingHandler.examples:
        if project["id"] == page.get("initialExample"):
            page["initialProject"] = {**project, "paths": _input_paths(folder)}
    DockingHandler.engine_paths = {"vina": vina, "smina": smina}

    try:
        server = DockingServer((host, port), DockingHandler)
    except OSError as exc:
        raise SystemExit(
            f"Port {port} is already in use ({exc.strerror or exc}). "
            f"Stop the other copy, or start with --port {int(port) + 1}."
        ) from None
    url = f"http://{host}:{port}/"
    print(f"Docking viewer running at {url}")
    print(f"Projects are saved in {projects_root}")
    print("Press Ctrl+C to stop.")
    if open_browser:
        threading.Timer(0.6, lambda: webbrowser.open(url)).start()
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")
    finally:
        server.server_close()
