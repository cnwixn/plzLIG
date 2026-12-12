#!/usr/bin/env python3
"""Build the Python 3.8 compatible Meeko wheel used by the offline bundle.

Meeko 0.6.1 is the last release that runs on Python 3.8, but a few constructs in
it are 3.9+ only. Adding `from __future__ import annotations`, shimming
`importlib.resources.files`, turning two `|` dictionary merges into `.update()`
and replacing two `dict[str, str]` defaults makes it import and run on 3.8
without touching the chemistry. The wheel is repacked with `wheel pack`, so its
RECORD stays valid, and `Requires-Python` is widened to >=3.8.

    python tools/build-meeko38.py

Needs `wheel` (pip install wheel) and a network connection the first time.
"""

from __future__ import annotations

import ast
import re
import shutil
import subprocess
import sys
import tempfile
import urllib.request
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
TARGET = ROOT / "wheels" / "linux-x86_64-py38"
VERSION = "0.6.1"
FUTURE_FILES = [
    "meeko/chemtempgen.py",
    "meeko/flexibility.py",
    "meeko/macrocycle.py",
    "meeko/molsetup.py",
    "meeko/polymer.py",
    "meeko/preparation.py",
    "meeko/utils/rdkitutils.py",
]
PATCHES = {
    "meeko/polymer.py": [(
        "from importlib.resources import files\n",
        "try:\n"
        "    from importlib.resources import files\n"
        "except ImportError:  # Python 3.8 has no importlib.resources.files\n"
        "    import importlib.util\n"
        "    def files(package):\n"
        "        spec = importlib.util.find_spec(package)\n"
        "        return pathlib.Path(spec.origin).parent\n",
    )],
    "meeko/chemtempgen.py": [
        ("    } | {\n", "    }\nacidic_proton_loc_canonical.update({\n"),
        ("    } | {\n", "    })\nacidic_proton_loc_canonical.update({\n"),
        ("        '[H][SX2][a]': 0, # thiophenol\n    }\n",
         "        '[H][SX2][a]': 0, # thiophenol\n    })\n"),
        ("pattern_to_label_mapping_standard = dict[str, str]",
         "pattern_to_label_mapping_standard = dict", -1),
        ("variant_dict = dict[str, tuple]", "variant_dict = dict", -1),
    ],
}


def download_wheel(destination: Path) -> Path:
    import json

    with urllib.request.urlopen(f"https://pypi.org/pypi/meeko/{VERSION}/json", timeout=60) as response:
        data = json.load(response)
    item = next(file for file in data["urls"] if file["filename"].endswith(".whl"))
    print("downloading", item["filename"])
    with urllib.request.urlopen(item["url"], timeout=300) as response:
        destination.write_bytes(response.read())
    return destination


def add_future_import(text: str) -> str:
    tree = ast.parse(text)
    lines = text.splitlines(True)
    insert = 0
    body = tree.body
    if body and isinstance(body[0], ast.Expr) and isinstance(body[0].value, ast.Constant) \
            and isinstance(body[0].value.value, str):
        insert = body[0].end_lineno
    for index in range(insert, len(lines)):
        stripped = lines[index].strip()
        if stripped and not stripped.startswith("#"):
            insert = index
            break
    lines.insert(insert, "from __future__ import annotations\n")
    return "".join(lines)


def main() -> int:
    TARGET.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp)
        source = work / f"meeko-{VERSION}-py3-none-any.whl"
        if not source.is_file():
            download_wheel(source)
        with zipfile.ZipFile(source) as archive:
            archive.extractall(work)

        for relative in FUTURE_FILES:
            path = work / relative
            path.write_text(add_future_import(path.read_text(encoding="utf-8")), encoding="utf-8")

        for relative, edits in PATCHES.items():
            path = work / relative
            text = path.read_text(encoding="utf-8")
            for edit in edits:
                old, new = edit[0], edit[1]
                count = edit[2] if len(edit) > 2 else 1
                if old not in text:
                    raise SystemExit(f"patch target missing in {relative}")
                text = text.replace(old, new, count)
            path.write_text(text, encoding="utf-8")

        metadata = work / f"meeko-{VERSION}.dist-info" / "METADATA"
        metadata.write_text(
            re.sub(r"(?m)^Requires-Python:.*$", "Requires-Python: >=3.8",
                   metadata.read_text(encoding="utf-8")),
            encoding="utf-8",
        )

        result = subprocess.run([sys.executable, "-m", "wheel", "pack", str(work), "-d", str(TARGET)],
                                capture_output=True, text=True)
        if result.returncode != 0:
            print(result.stdout, result.stderr)
            raise SystemExit("wheel pack failed - is the 'wheel' package installed?")
    print("wrote", TARGET / f"meeko-{VERSION}-py3-none-any.whl")
    return 0


if __name__ == "__main__":
    sys.exit(main())
