"""Re-run the scorers and compare them against the committed reference vectors.

Issue #13, action 13.11. Usable by hand::

    conda run -n crisprhawk-dev python -m tests.reference.rescore cas9_ngg_20
    conda run -n crisprhawk-dev python -m tests.reference.rescore all

and used by ``tests/test_reference_vectors.py``, which invokes it as a
subprocess rather than importing it.

Why a subprocess
----------------
Loading the scoring models into a process and then letting that process fork a
``ProcessPoolExecutor`` deadlocks: the child inherits a lock no thread in it will
ever release, and sits at zero CPU forever. Measured, both ways round - with
``tests/test_reference_vectors.py`` ahead of ``tests/test_scoring.py``, which is
pytest's own alphabetical order, the suite hangs; reversed, the same tests pass
in 4.3 s. ``test_scoring.py`` reaches the pool through ``azimuth_score`` and its
siblings, and this module reaches the models directly through
``capture_scores.capture_config``, so one test run would poison the other.

Keeping the models out of the pytest process removes that coupling entirely,
rather than papering over it with an ordering rule a future test would break.
It is the same fork-unsafety family as the crashes action 13.10 records, and it
is a production concern too, not only a test one: ``_scoring_guides_cas9`` runs
the pooled scorers in sequence in one process.

What it checks
--------------
Each named configuration is re-scored with ``capture_scores.capture_config`` -
the code that produced the vectors - and compared cell by cell against the
committed files through :mod:`tests.parity`. Agreement has to be **bit-exact**:
the configuration is the batching the vectors were captured with, so there is no
reason for a single bit to move, and a tolerance here would hide exactly what
the vectors exist to catch.
"""

import argparse
import os
import sys
from time import time
from typing import Dict, List, Optional, Union

from .. import parity
from . import vectors
from .capture_scores import CAS9_SCORES, CPF1_SCORES, ELEVATION_SCORES, capture_config
from .capture_scores import Cell, load_pairs
from .guides import CONFIGS, repo_root

#: The committed files holding the scores this module re-runs. CRISPRon and
#: sgDesigner are not here: they are shell pipelines into other environments,
#: captured by their own modules, and re-running them is not a unit test.
COMMITTED = (CAS9_SCORES, ELEVATION_SCORES, CPF1_SCORES)


def committed_cells(repo: str) -> Dict[str, Dict[str, Cell]]:
    """Read every committed in-process score into one table.

    Parameters
    ----------
    repo : str
        Repository root.

    Returns
    -------
    dict
        ``{ref_id: {score: cell}}`` across the three files.
    """
    table: Dict[str, Dict[str, Cell]] = {}
    for path in COMMITTED:
        _, rows, _ = vectors.read_scores(os.path.join(repo, path))
        for row in rows:
            key = str(row[vectors.KEY_COLUMN])
            table.setdefault(key, {}).update(
                {
                    column: cell
                    for column, cell in row.items()
                    if column != vectors.KEY_COLUMN
                }
            )
    return table


def compare_config(
    name: str, repo: str, expected: Dict[str, Dict[str, Cell]], verbose: bool
) -> List[str]:
    """Re-score one configuration and compare it against the committed cells.

    Parameters
    ----------
    name : str
        Configuration name.
    repo : str
        Repository root.
    expected : dict
        The committed cells, from :func:`committed_cells`.
    verbose : bool
        Print a line per column.

    Returns
    -------
    list of str
        One message per column that did not agree exactly; empty when all did.
    """
    config = next(item for item in CONFIGS if item.name == name)
    pairs = load_pairs(repo)[name]
    started = time()
    captured = capture_config(config, pairs, False)

    given: Dict[str, Dict[str, Union[float, str]]] = {}
    for score, by_key in captured.items():
        for key, value in by_key.items():
            given.setdefault(key, {})[score] = value
    scores = sorted({score for row in given.values() for score in row})

    missing = [key for key in given if key not in expected]
    if missing:
        return [
            f"{name}: {len(missing)} re-scored guides are in no committed file, "
            f"e.g. {missing[:5]}"
        ]
    subset = {
        key: {score: expected[key][score] for score in scores if score in expected[key]}
        for key in given
    }
    result = parity.compare_cells(scores, subset, given)
    problems: List[str] = []
    for report in result.columns:
        agreed = report.exact == report.rows
        if verbose:
            sys.stdout.write(
                f"   {name}/{report.name}: {report.rows} rows, "
                f"{'exact' if agreed else 'DIFFERS'}"
                + (
                    ""
                    if agreed
                    else f", worst {report.max_abs:.3e} at {report.max_abs_key}"
                )
                + "\n"
            )
        if not agreed:
            problems.append(
                f"{name}/{report.name}: {report.rows - report.exact} of "
                f"{report.rows} rows differ, worst {report.max_abs:.3e} at "
                f"{report.max_abs_key}, {report.mismatches} in a mismatch class"
            )
    if verbose:
        sys.stdout.write(f"   {name}: compared in {time() - started:.1f}s\n")
    return problems


def main(argv: Optional[List[str]] = None) -> int:
    """Compare the named configurations against the committed vectors.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments.

    Returns
    -------
    int
        ``0`` when every compared cell is bit-identical, ``1`` otherwise.
    """
    known = [config.name for config in CONFIGS]
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "configs",
        nargs="+",
        help=f"configuration names ({', '.join(known)}), or 'all'",
    )
    parser.add_argument("--quiet", action="store_true", help="print only failures")
    args = parser.parse_args(argv)
    names = known if "all" in args.configs else args.configs
    unknown = [name for name in names if name not in known]
    if unknown:
        parser.error(f"unknown configuration(s): {', '.join(unknown)}")

    repo = repo_root()
    os.chdir(repo)
    expected = committed_cells(repo)
    problems: List[str] = []
    for name in names:
        problems.extend(compare_config(name, repo, expected, not args.quiet))
    if problems:
        sys.stderr.write("\n".join(problems) + "\n")
        return 1
    sys.stdout.write(
        f"{len(names)} configuration(s) reproduce the committed vectors exactly\n"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
