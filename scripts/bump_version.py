#!/usr/bin/env python3
"""Set the project version in the one place that defines it, and in the few
files that cannot read it.

``src/synowl/_version.py`` is the source of truth: the package re-exports it and
``pyproject.toml`` reads it through ``[tool.setuptools.dynamic]``. Three files
are not Python and cannot import it, so they are rewritten here:

* ``CITATION.cff``      -- ``version:``
* ``README.md``         -- the ``version = {...}`` line of the BibTeX block
* ``CHANGELOG.md``      -- a new heading, and the link reference at the bottom

Usage::

    python3 scripts/bump_version.py 0.2.0
    python3 scripts/bump_version.py --check     # fail if the files disagree

``--check`` is what the test suite runs, so a hand-edit that updates only some
of them is caught rather than shipped.
"""

from __future__ import annotations

import argparse
import datetime as _dt
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

VERSION_FILE = os.path.join(ROOT, "src", "synowl", "_version.py")
CITATION = os.path.join(ROOT, "CITATION.cff")
README = os.path.join(ROOT, "README.md")
CHANGELOG = os.path.join(ROOT, "CHANGELOG.md")

SEMVER = re.compile(r"^\d+\.\d+\.\d+(?:[-+][0-9A-Za-z.-]+)?$")


def _read(path: str) -> str:
    with open(path, encoding="utf-8") as handle:
        return handle.read()


def _write(path: str, text: str) -> None:
    with open(path, "w", encoding="utf-8") as handle:
        handle.write(text)


def current() -> str:
    """The version as ``_version.py`` states it."""
    match = re.search(r'^__version__\s*=\s*"([^"]+)"', _read(VERSION_FILE), re.M)
    if not match:
        raise SystemExit(f"no __version__ found in {VERSION_FILE}")
    return match.group(1)


def citation_version() -> str:
    match = re.search(r"^version:\s*(\S+)\s*$", _read(CITATION), re.M)
    return match.group(1).strip('"\'') if match else ""


def readme_version() -> str:
    match = re.search(r"^\s*version\s*=\s*\{([^}]+)\}", _read(README), re.M)
    return match.group(1).strip() if match else ""


def check() -> int:
    """Report every file whose version disagrees with ``_version.py``."""
    want = current()
    found = {"CITATION.cff": citation_version(), "README.md": readme_version()}
    bad = {name: got for name, got in found.items() if got != want}
    if bad:
        print(f"_version.py says {want!r}, but:", file=sys.stderr)
        for name, got in bad.items():
            print(f"  {name}: {got!r}", file=sys.stderr)
        print("\nrun: python3 scripts/bump_version.py " + want, file=sys.stderr)
        return 1
    print(f"all files agree on {want}")
    return 0


def bump(new: str, *, date: str = "") -> None:
    old = current()
    date = date or _dt.date.today().isoformat()

    _write(VERSION_FILE, re.sub(r'^__version__\s*=\s*"[^"]+"',
                                f'__version__ = "{new}"',
                                _read(VERSION_FILE), count=1, flags=re.M))

    _write(CITATION, re.sub(r"^version:\s*\S+\s*$", f"version: {new}",
                            _read(CITATION), count=1, flags=re.M))

    _write(README, re.sub(r"^(\s*version\s*=\s*)\{[^}]+\}", rf"\g<1>{{{new}}}",
                          _read(README), count=1, flags=re.M))

    # a new, empty section at the top of the changelog, left for you to fill in
    text = _read(CHANGELOG)
    if f"## [{new}]" not in text:
        anchor = re.search(r"^## \[", text, re.M)
        if anchor:
            section = (f"## [{new}] - {date}\n\n### Added\n\n### Changed\n\n"
                       f"### Fixed\n\n")
            text = text[: anchor.start()] + section + text[anchor.start():]
    if f"[{new}]:" not in text:
        text = text.rstrip("\n") + (
            f"\n[{new}]: https://github.com/trvinh/SynOWL/releases/tag/v{new}\n")
    _write(CHANGELOG, text)

    print(f"{old} -> {new}")
    print("  src/synowl/_version.py   (the source of truth)")
    print("  CITATION.cff")
    print("  README.md                (BibTeX block)")
    print("  CHANGELOG.md             (new section + link)")
    print("\npyproject.toml needs no change: it reads _version.py.")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(prog="bump_version", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("version", nargs="?", help="the new version, e.g. 0.2.0")
    ap.add_argument("--check", action="store_true",
                    help="only verify that every file agrees")
    ap.add_argument("--date", default="", help="release date (default: today)")
    args = ap.parse_args(argv)

    if args.check or not args.version:
        if not args.version and not args.check:
            print(f"current version: {current()}")
            return check()
        return check()
    if not SEMVER.match(args.version):
        ap.error(f"{args.version!r} is not a semantic version like 0.2.0")
    bump(args.version, date=args.date)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
