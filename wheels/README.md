# Offline wheels

`launch.py` installs from a folder named `<system>-<machine>-py<XY>` here when one
matches the machine and Python it is running, using `pip --no-index`. Nothing is
downloaded; the whole environment comes from these files.

Currently shipped:

| Folder | For | Contents |
| --- | --- | --- |
| `linux-x86_64-py38` | Ubuntu/Debian style Linux, x86_64, Python 3.8 | numpy 1.24.4, scipy 1.10.1, rdkit 2024.3.2, gemmi 0.7.1, Pillow 10.4.0, meeko 0.6.1 (patched) |

All the Linux wheels are `manylinux_2_17`/`manylinux2014`, so they need glibc 2.17
or newer (Ubuntu 16.04 and later). They were chosen as the last releases that
still build for CPython 3.8.

## Why meeko is patched

Meeko 0.6.1 is the last release that runs on Python 3.8 — 0.7 and newer need
Python 3.9 or newer. Two things in 0.6.1 itself need 3.8 attention, so the wheel
here is rebuilt from the published one with:

* `from __future__ import annotations` added to the seven modules that call
  `dict[...]`/`list[...]` in annotations (3.9 syntax at run time),
* a small shim for `importlib.resources.files` (3.9+),
* two `{...} | {...}` dictionary merges rewritten as `.update(...)` (3.9+),
* two `dict[str, str]` parameter defaults replaced by the bare `dict` (3.9+),
* `Requires-Python` widened to `>=3.8`.

Nothing chemical is changed. The patches are reproducible with
`tools/build-meeko38.py` in this repository, and the result is a drop-in
replacement: the same code runs unchanged on Python 3.9 and newer.

## Rebuilding the folder

On a machine with a network:

```
pip download --only-binary=:all: \
    --platform manylinux_2_17_x86_64 --python-version 38 \
    --implementation cp --abi cp38 \
    numpy==1.24.4 scipy==1.10.1 rdkit==2024.3.2 gemmi==0.7.1 pillow==10.4.0 \
    -d wheels/linux-x86_64-py38
python tools/build-meeko38.py     # adds the patched meeko 0.6.1 wheel
```

Then check that the folder is a complete set (`rdkit` pulls `Pillow`, so a missing
Pillow shows up here):

```
pip download --no-index --find-links wheels/linux-x86_64-py38 --only-binary=:all: \
    --platform manylinux_2_17_x86_64 --python-version 38 --implementation cp --abi cp38 \
    numpy==1.24.4 scipy==1.10.1 rdkit==2024.3.2 gemmi==0.7.1 pillow==10.4.0 \
    -d /tmp/check
```

`requirements.txt` carries the same numbers behind `python_version < "3.9"`
markers (and points at the patched Meeko wheel), so a manual install on 3.8 lands
on exactly this set.

Licences: each wheel carries its own (numpy/meeko/scipy/Pillow BSD, RDKit BSD,
gemmi MPL-2.0). They are listed in `THIRD_PARTY_NOTICES.md`.
