import base64
import io
import json
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch
import zipfile

from ligand_docking import cli, prep, report, serve
from ligand_docking.pdbqt import parse_vina_out

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "1iep"


def encoded(data):
    return base64.b64encode(data).decode()


class ProjectTests(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.handler = object.__new__(serve.DockingHandler)
        self.handler.projects_root = self.root / "projects"
        self.handler.work_root = self.root / "work"
        self.handler.examples = ()

    def test_examples_are_read_only_and_exportable(self):
        self.handler.examples = tuple(serve._example_projects(EXAMPLE.parent))
        projects = self.handler._list_projects()
        self.assertEqual([p["name"] for p in projects], ["1IEP", "1S63"])
        for project in projects:
            key = project["id"]
            self.assertTrue(project["example"])
            self.assertEqual(len(project["center"]), 3)
            loaded = self.handler._load_project(key)
            self.assertEqual(len(loaded["poses"]), len(project["poses"]))
            self.assertTrue(loaded["receptor_pdb"])
            with zipfile.ZipFile(io.BytesIO(self.handler._export_zip(key))) as archive:
                self.assertEqual(archive.read("poses.pdbqt"),
                                 self.handler._project_file(key, "poses.pdbqt").read_bytes())
                restored = self.handler._results_from_zip(archive)
                self.assertEqual(restored["project"]["poses"], project["poses"])
                self.assertEqual(set(restored["files"]), {"receptor.pdbqt", "ligand.pdbqt"})
        self.assertFalse(self.handler.projects_root.exists())

    def test_missing_example_data_is_optional(self):
        (self.root / "1iep").mkdir()
        self.assertEqual(list(serve._example_projects(self.root)), [])

    def test_project_round_trip_with_identical_filenames(self):
        def fake(engine, receptor, ligand, output, **kwargs):
            self.assertEqual(receptor.read_bytes(), b"receptor")
            self.assertEqual(ligand.read_bytes(), b"ligand")
            output.write_bytes((EXAMPLE / "vina_out.pdbqt").read_bytes())
            return {"poses": parse_vina_out(output.read_text()), "log": ""}

        with patch.object(serve, "run_dock", fake):
            result = self.handler._dock(dict(
                receptor_name="out.pdbqt", ligand_name="out.pdbqt",
                receptor_b64=encoded(b"receptor"), ligand_b64=encoded(b"ligand"),
                center=[0, 0, 0], size=[1, 1, 1]))
        key = result["project"]["id"]
        self.assertFalse(list(self.handler.work_root.iterdir()))
        self.assertEqual(self.handler._load_project(key)["poses"], result["poses"])
        self.assertEqual(self.handler._project_file(key, "ligand.pdbqt").read_bytes(), b"ligand")
        for bad in ("", key[:8], key[:-1]):
            with self.assertRaises((ValueError, FileNotFoundError)):
                self.handler._project_file(bad, "ligand.pdbqt")
        archive = self.handler._export_zip(key)
        data = self.handler._handle_import_results({"file_b64": encoded(archive)})
        self.assertEqual(data["project"]["poses"], result["project"]["poses"])
        self.assertEqual(data["files"]["receptor.pdbqt"], encoded(b"receptor"))

    def test_corrupt_project_does_not_break_listing(self):
        for i, content in enumerate((b"[]", b"{}", b"\xff", b"{")):
            folder = self.handler.projects_root / str(i)
            folder.mkdir(parents=True)
            (folder / "project.json").write_bytes(content)
        self.assertEqual(self.handler._list_projects(), [])

    def test_reject_bad_settings(self):
        for values in ("123", [1, 2], [1, 2, True], [1, 2, "inf"], [1, 2, "nan"]):
            with self.assertRaises(ValueError):
                serve._numbers(values, "size")
        for value in (False, 1.5, -1, 0, "0"):
            with self.assertRaises(ValueError):
                serve._positive_int(value, "count")
        for body in ("[]", '{"a":NaN}', '{"a":1e500}'):
            with self.assertRaises(ValueError):
                serve._object(body)

    def test_bad_archive(self):
        for data in ({"summary.json": "[]"}, {"other/poses.pdb": "duplicate"},
                     {"summary.json": json.dumps({"scores": [{"affinity": "bad"}]})}):
            output = io.BytesIO()
            with zipfile.ZipFile(output, "w") as archive:
                archive.writestr("poses.pdb", "ATOM      1")
                for name, content in data.items():
                    archive.writestr(name, content)
            with self.assertRaises(ValueError):
                self.handler._handle_import_results({"file_b64": encoded(output.getvalue())})

    def test_empty_receptor_fails_before_external_program(self):
        path = self.root / "empty.pdb"
        path.write_text("END\n")
        with self.assertRaises(prep.PrepError):
            prep.prepare_receptor(path, self.root / "out.pdbqt")

    def test_smina_scores_and_unscored_poses(self):
        atom = next(line for line in (EXAMPLE / "vina_out.pdbqt").read_text().splitlines()
                    if line.startswith("ATOM"))
        poses = parse_vina_out("MODEL 1\nREMARK minimizedAffinity -4.0\n"
                               f"REMARK minimizedRMSD 1.5 2.0\n{atom}\nENDMDL\nMODEL 2\n{atom}\n")
        self.assertEqual((poses[0].affinity, poses[0].rmsd_lb, poses[0].rmsd_ub), (-4, 1.5, 2))
        self.assertIsNone(poses[1].affinity)

    def test_non_pdb_formats_preserved(self):
        for ext in ("sdf", "mol2"):
            path = self.root / ("fixture." + ext)
            path.write_text("sample text")
            poses, fmt = report._load_poses(path)
            self.assertEqual(fmt, ext)
            self.assertEqual(poses[0].pdb, "sample text")

    def test_empty_viewer(self):
        with patch.object(cli, "run_server") as server:
            self.assertEqual(cli.main(["serve"]), 0)
            page = server.call_args[0][0]
            self.assertEqual(page["poses"], [])
            self.assertTrue(page["serverMode"])
