"""Make ``src/`` importable and locate the demo dataset the tests run on.

The dataset is *committed* at ``input/synthetic/`` rather than generated here:
the generator is a maintenance tool kept outside the repository, so a clone has
everything it needs to run the suite.  Regenerating it is a deliberate act that
ends in a commit, not something that happens silently on every test run.
"""

from __future__ import annotations

import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC = os.path.join(ROOT, "src")
if SRC not in sys.path:
    sys.path.insert(0, SRC)

DATA = os.path.join(ROOT, "input", "synthetic")

_FIXTURE = None


def synthetic_fixture():
    """Paths into the committed demo dataset (resolved once per test run)."""
    global _FIXTURE
    if _FIXTURE is None:
        paths = {
            "orthologs": os.path.join(DATA, "orthologs.tsv"),
            "phyloprofile": os.path.join(DATA, "orthologs.phyloprofile"),
            "gff_map": os.path.join(DATA, "taxa_gff.tsv"),
            "reference_gff": os.path.join(DATA, "reference.gff3"),
            "seeds": os.path.join(DATA, "seeds.txt"),
            "gff_dir": os.path.join(DATA, "gff"),
            "cases": os.path.join(DATA, "CASES.md"),
            "root": DATA,
        }
        missing = [k for k, v in paths.items() if k != "root" and not os.path.exists(v)]
        if missing:
            raise FileNotFoundError(
                f"the demo dataset is incomplete at {DATA}: missing {', '.join(missing)}. "
                "It is committed to the repository; restore it from git rather than "
                "regenerating, unless you mean to change it."
            )
        _FIXTURE = paths
    return _FIXTURE


def taxa():
    """The taxon ids of the demo dataset, read from its GFF map."""
    with open(synthetic_fixture()["gff_map"], encoding="utf-8") as handle:
        rows = [line.split("\t") for line in handle.read().splitlines() if line.strip()]
    return [r[0] for r in rows[1:]]
