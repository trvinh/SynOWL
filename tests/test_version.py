"""The version lives in one file; these tests stop copies of it drifting."""

import os
import re
import unittest

from conftest_paths import ROOT  # noqa: F401  (also puts src/ on sys.path)

import synowl


def _read(*parts):
    with open(os.path.join(ROOT, *parts), encoding="utf-8") as handle:
        return handle.read()


class TestVersionIsSingleSourced(unittest.TestCase):
    def test_the_package_exports_what_the_version_module_states(self):
        from synowl import _version

        self.assertEqual(synowl.__version__, _version.__version__)

    def test_it_looks_like_a_semantic_version(self):
        self.assertRegex(synowl.__version__, r"^\d+\.\d+\.\d+([-+][0-9A-Za-z.-]+)?$")

    def test_pyproject_reads_it_rather_than_restating_it(self):
        """A literal `version = "x.y.z"` in pyproject.toml is the bug this catches."""
        text = _read("pyproject.toml")
        self.assertIn('version = { attr = "synowl._version.__version__" }', text)
        self.assertRegex(text, r'dynamic\s*=\s*\[\s*"version"\s*\]')
        project = text.split("[project]", 1)[1].split("\n[", 1)[0]
        self.assertNotRegex(project, r'^version\s*=\s*"', )

    def test_the_cli_reports_it(self):
        from synowl.app import main

        with self.assertRaises(SystemExit) as ctx:
            main(["--version"])
        self.assertEqual(ctx.exception.code, 0)

    def test_citation_and_readme_agree(self):
        """CITATION.cff and the README's BibTeX cannot import Python."""
        import importlib.util

        spec = importlib.util.spec_from_file_location(
            "bump_version", os.path.join(ROOT, "scripts", "bump_version.py"))
        bump = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(bump)

        self.assertEqual(bump.current(), synowl.__version__)
        self.assertEqual(bump.citation_version(), synowl.__version__,
                         "CITATION.cff is stale: run scripts/bump_version.py")
        self.assertEqual(bump.readme_version(), synowl.__version__,
                         "the README BibTeX is stale: run scripts/bump_version.py")

    def test_the_changelog_has_a_section_for_it(self):
        self.assertIn(f"## [{synowl.__version__}]", _read("CHANGELOG.md"))
