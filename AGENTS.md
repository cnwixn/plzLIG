# Working on plzLIG

## Code map

- The distribution is `plzLIG`. Preserve the `ligand_docking` Python module and existing command names.
- `launch.py` prepares the environment. `ligand_docking/cli.py` supplies the CLI and `serve.py` handles the loopback server, saved projects and ZIP import and export.
- `report.py` renders the same viewer for local sessions and standalone reports. Keep the embedded data marker in `viewer/index.html` intact.
- The browser logic and styles live in `ligand_docking/viewer/index.html`. Keep `viewer/parser.js` and `pdbqt.py` consistent for missing scores, pose counts and formats. Avoid editing generated third-party assets.

## Run and verify

Run from the repository root with a disposable environment.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python -m ligand_docking engines
python launch.py --no-venv --no-open --port 8766
```

Open <http://127.0.0.1:8766>. For viewer changes, use the bundled examples and a fresh browser profile.

1. Verify the builder and both editor choices. Drag, zoom and spin the 3D preview. Confirm that Reset view restores the initial orientation and framing and stops the preview spin independently of Docking. Check the empty workspace with `--empty`.
2. Switch between tabs and poses quickly. Expand and restore each viewport, hide and show the sidebar and resize the browser. Check narrow and desktop layouts for clipped controls or blank canvases.
3. Open both 1IEP and 1S63 under Projects, export a result, import it and change inputs. Verify that the active files and scores belong to the current result. Keep bundled examples read-only. After sending a structure to Docking, check that wrapped status text stays above the Setup card at short window heights.
4. Generate a standalone report with the following command. Stop the server and open `out/demo.html` locally. Keep the companion JavaScript files beside the HTML. Check for console errors and verify that expanding and restoring each view works.

```sh
python -m ligand_docking view --receptor examples/1iep/receptor.pdb --poses examples/1iep/vina_out.pdbqt -o out/demo.html
```

Unit tests mock engine output. Distinguish those tests from actual engine runs. Keep the Python 3.8 compatibility path and verify launcher changes in a clean copy. The `--reinstall` flag removes the project's private environment.

## Before committing

Keep the server bound to loopback by default. Treat uploaded filenames, project metadata and ZIP entries as untrusted. Preserve third-party licences and update `THIRD_PARTY_NOTICES.md` when bundled software changes. Keep the UI, README and agent notes in English. Exclude local projects, personal data, environments and generated outputs. Review `git status --short`, `git diff --check` and any new binary files for local paths or credentials.
