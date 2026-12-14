"""The single source of truth for the project version.

Everything else derives from this one line:

* ``synowl.__version__`` re-exports it;
* ``pyproject.toml`` reads it through ``[tool.setuptools.dynamic]``, so the
  packaging metadata never states a version of its own;
* ``CITATION.cff``, the README's BibTeX block and ``CHANGELOG.md`` are not
  Python and cannot import it, so ``scripts/bump_version.py`` rewrites them and
  a test fails if they ever drift apart.

Keeping it in its own module rather than in ``__init__.py`` means setuptools can
read it without importing the package, which would otherwise drag the whole
import graph into the build.
"""

__version__ = "0.0.1"
