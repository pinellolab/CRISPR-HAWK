"""Compare a candidate's output against the committed reference vectors.

Issue #13, action 13.9. Importable from a test, and runnable directly::

    conda run -n crisprhawk-dev python -m tests.parity \\
        tests/data/reference/scores_cas9.tsv /path/to/candidate.tsv

It takes either kind of reference artefact: a score vector TSV, or a feature
matrix ``.npz`` beside its ``.meta.json``.

What it reports, and what it does not
-------------------------------------
This module **reports**; it does not decide. Issue #13 is explicit that the
tolerance belongs to each port's own acceptance criterion, not to the reference
set, and the right tolerance differs by score: CFD-on is table arithmetic and
should agree to the bit, while PLM-CRISPR runs in ``float32`` and cannot be
expected to. So :func:`compare_scores` returns measurements and the exit status
of ``__main__`` reflects only *structural* disagreement - a missing column, a
missing row, or a mismatch class below - never the size of a numeric gap.

Why the mismatch classes exist
------------------------------
A single "max divergence" number hides the failures that matter most, because
they are not numeric at all. A reference cell is one of three things: a number,
``nan`` for a row outside the score's domain, or ``!ClassName`` for a row the
scorer refused. A port can get the arithmetic right everywhere and still be
wrong by answering where the original declined to, or declining where it
answered - and that divergence has no magnitude, so it cannot appear in a
maximum. The four classes are counted separately:

``nan_expected_value_given``
    Reference ``nan``, candidate a number: a port that lost a domain check.
``value_expected_nan_given``
    The reverse: a port that rejects a row the original scored.
``raise_expected_value_given``
    Reference ``!Error``, candidate a number. Worth its own class because it is
    how issue #24's silent-scoring defect would look if a port "fixed" it by
    accident, which is a behaviour change whether or not it is an improvement.
``value_expected_raise_given``
    The reverse: a port that refuses a row the original scored.

``nan`` against ``nan`` is agreement, and ``!X`` against ``!X`` is agreement;
:func:`vectors.same_cell` is the authority on both. A refusal against a
*different* refusal is counted in :attr:`ColumnReport.different_raise` rather
than silently passing, since two ports can refuse for unrelated reasons.

Relative divergence
-------------------
Reported as ``|a - b| / max(|a|, |b|)``, which is symmetric and needs no
reference-is-denominator convention. It is undefined when both values are zero,
and in that case the pair agrees exactly and contributes nothing. Rows where
either side is ``nan`` or a refusal never enter either maximum: they are
accounted for in the classes above instead, so the maxima describe only the
cells where both sides produced a number.
"""

import argparse
import math
import os
import sys
from typing import Dict, List, Optional, Sequence, Union

import numpy as np

from .reference import vectors

#: A cell: a score, ``nan``, or ``!ExceptionName``.
Cell = Union[float, str]

#: Suffix that marks a feature-matrix artefact rather than a score TSV.
FEATURES_SUFFIX = ".npz"


class ColumnReport:
    """What one score column's comparison measured.

    Attributes
    ----------
    name : str
        The column.
    rows : int
        Rows compared, that is rows present in both files.
    agree : int
        Cells :func:`vectors.same_cell` calls equal.
    exact : int
        Numeric cells that are bit-identical. Always at most *agree*; the gap
        between them is the cells that agree only within floating-point noise.
    max_abs, max_rel : float
        Largest absolute and relative divergence over cells where both sides are
        numbers. ``0.0`` when there are none.
    max_abs_key, max_rel_key : str or None
        The ``ref_id`` each maximum occurs at.
    nan_expected_value_given, value_expected_nan_given : int
    raise_expected_value_given, value_expected_raise_given : int
        The four mismatch classes; see the module docstring.
    different_raise : int
        Both sides refused, with different exception classes.
    """

    def __init__(self, name: str) -> None:
        """Start an empty report.

        Parameters
        ----------
        name : str
            The column being compared.
        """
        self.name = name
        self.rows = 0
        self.agree = 0
        self.exact = 0
        self.max_abs = 0.0
        self.max_rel = 0.0
        self.max_abs_key: Optional[str] = None
        self.max_rel_key: Optional[str] = None
        self.nan_expected_value_given = 0
        self.value_expected_nan_given = 0
        self.raise_expected_value_given = 0
        self.value_expected_raise_given = 0
        self.different_raise = 0

    @property
    def mismatches(self) -> int:
        """Total cells in a mismatch class.

        Returns
        -------
        int
            The sum of the four classes and the differing-refusal count.
        """
        return (
            self.nan_expected_value_given
            + self.value_expected_nan_given
            + self.raise_expected_value_given
            + self.value_expected_raise_given
            + self.different_raise
        )

    def add(self, key: str, expected: Cell, given: Cell) -> None:
        """Account for one cell.

        Parameters
        ----------
        key : str
            The row's ``ref_id``.
        expected : float or str
            The reference cell.
        given : float or str
            The candidate cell.
        """
        self.rows += 1
        if vectors.same_cell(expected, given):
            self.agree += 1
            if not isinstance(expected, str) and not isinstance(given, str):
                if _bits(expected) == _bits(given):
                    self.exact += 1
            else:
                self.exact += 1
            return
        self._classify(key, expected, given)

    def _classify(self, key: str, expected: Cell, given: Cell) -> None:
        """Put a disagreeing cell in its class, or measure its divergence.

        Parameters
        ----------
        key : str
            The row's ``ref_id``.
        expected : float or str
            The reference cell.
        given : float or str
            The candidate cell.
        """
        expected_raised = vectors.raised_name(expected)
        given_raised = vectors.raised_name(given)
        if expected_raised is not None and given_raised is not None:
            self.different_raise += 1
            return
        if expected_raised is not None:
            self.raise_expected_value_given += 1
            return
        if given_raised is not None:
            self.value_expected_raise_given += 1
            return
        expected_nan = math.isnan(expected)  # type: ignore[arg-type]
        given_nan = math.isnan(given)  # type: ignore[arg-type]
        if expected_nan:
            self.nan_expected_value_given += 1
            return
        if given_nan:
            self.value_expected_nan_given += 1
            return
        absolute = abs(float(expected) - float(given))
        if absolute > self.max_abs:
            self.max_abs = absolute
            self.max_abs_key = key
        scale = max(abs(float(expected)), abs(float(given)))
        relative = absolute / scale if scale else 0.0
        if relative > self.max_rel:
            self.max_rel = relative
            self.max_rel_key = key

    def line(self) -> str:
        """Render the report as one line.

        Returns
        -------
        str
            A fixed-width summary.
        """
        where = f" at {self.max_abs_key}" if self.max_abs_key else ""
        return (
            f"{self.name:24s} rows {self.rows:6d}  exact {self.exact:6d}  "
            f"agree {self.agree:6d}  max_abs {self.max_abs:.3e}  "
            f"max_rel {self.max_rel:.3e}  mismatches {self.mismatches:4d}{where}"
        )

    def classes(self) -> List[str]:
        """Render the non-zero mismatch classes.

        Returns
        -------
        list of str
            One line per class that occurred; empty when none did.
        """
        counted = (
            ("nan_expected_value_given", self.nan_expected_value_given),
            ("value_expected_nan_given", self.value_expected_nan_given),
            ("raise_expected_value_given", self.raise_expected_value_given),
            ("value_expected_raise_given", self.value_expected_raise_given),
            ("different_raise", self.different_raise),
        )
        return [f"    {name}: {count}" for name, count in counted if count]


def _bits(value: float) -> bytes:
    """Return a float's bit pattern, so equality is bit equality.

    ``0.0 == -0.0`` is true and ``nan == nan`` is false, neither of which is what
    "the same number came out" means when the question is whether a port
    reproduces a stored value.

    Parameters
    ----------
    value : float
        The value.

    Returns
    -------
    bytes
        Its eight bytes.
    """
    return np.float64(value).tobytes()


class ParityResult:
    """The whole comparison: per-column reports plus structural differences.

    Attributes
    ----------
    columns : list of ColumnReport
        One per column present in both files, in reference order.
    missing_columns, extra_columns : list of str
        Columns the candidate lacks, and columns it adds.
    missing_rows, extra_rows : list of str
        ``ref_id``s the candidate lacks, and ones it adds.
    """

    def __init__(self) -> None:
        """Start an empty result."""
        self.columns: List[ColumnReport] = []
        self.missing_columns: List[str] = []
        self.extra_columns: List[str] = []
        self.missing_rows: List[str] = []
        self.extra_rows: List[str] = []

    @property
    def structural(self) -> int:
        """How many structural differences there are.

        Returns
        -------
        int
            Missing or extra columns and rows, and cells in a mismatch class.
        """
        return (
            len(self.missing_columns)
            + len(self.extra_columns)
            + len(self.missing_rows)
            + len(self.extra_rows)
            + sum(column.mismatches for column in self.columns)
        )

    @property
    def max_abs(self) -> float:
        """Largest absolute divergence over every column.

        Returns
        -------
        float
            The maximum, or ``0.0`` when nothing was compared.
        """
        return max((column.max_abs for column in self.columns), default=0.0)

    @property
    def max_rel(self) -> float:
        """Largest relative divergence over every column.

        Returns
        -------
        float
            The maximum, or ``0.0`` when nothing was compared.
        """
        return max((column.max_rel for column in self.columns), default=0.0)

    def report(self) -> str:
        """Render the whole result.

        Returns
        -------
        str
            A multi-line report, ending without a newline.
        """
        lines: List[str] = []
        for column in self.columns:
            lines.append(column.line())
            lines.extend(column.classes())
        for label, names in (
            ("columns missing from the candidate", self.missing_columns),
            ("columns the candidate adds", self.extra_columns),
        ):
            if names:
                lines.append(f"  {label}: {', '.join(sorted(names))}")
        for label, keys in (
            ("rows missing from the candidate", self.missing_rows),
            ("rows the candidate adds", self.extra_rows),
        ):
            if keys:
                shown = ", ".join(sorted(keys)[:10])
                more = f" (+{len(keys) - 10} more)" if len(keys) > 10 else ""
                lines.append(f"  {label}: {len(keys)} - {shown}{more}")
        return "\n".join(lines)


def compare_cells(
    columns: Sequence[str],
    expected: Dict[str, Dict[str, Cell]],
    given: Dict[str, Dict[str, Cell]],
) -> ParityResult:
    """Compare two already-parsed tables.

    Separate from :func:`compare_scores` so a test can compare values it holds in
    memory - a freshly computed port's output, say - without writing a file
    first.

    Parameters
    ----------
    columns : Sequence[str]
        Reference column order.
    expected : dict
        ``{ref_id: {column: cell}}`` from the reference.
    given : dict
        The same shape, from the candidate.

    Returns
    -------
    ParityResult
        The comparison.
    """
    result = ParityResult()
    expected_keys = set(expected)
    given_keys = set(given)
    result.missing_rows = sorted(expected_keys - given_keys)
    result.extra_rows = sorted(given_keys - expected_keys)
    shared_keys = [key for key in expected if key in given]

    given_columns = {column for row in given.values() for column in row}
    expected_columns = {column for row in expected.values() for column in row}
    result.missing_columns = sorted(expected_columns - given_columns)
    result.extra_columns = sorted(given_columns - expected_columns)

    for column in columns:
        if column in result.missing_columns:
            continue
        report = ColumnReport(column)
        for key in shared_keys:
            if column not in expected[key] or column not in given[key]:
                continue
            report.add(key, expected[key][column], given[key][column])
        result.columns.append(report)
    return result


def _as_table(
    columns: Sequence[str], rows: Sequence[Dict[str, Cell]]
) -> Dict[str, Dict[str, Cell]]:
    """Index vector-file rows by their key.

    Parameters
    ----------
    columns : Sequence[str]
        The score columns.
    rows : Sequence[dict]
        Rows as :func:`vectors.read_scores` returns them.

    Returns
    -------
    dict
        ``{ref_id: {column: cell}}``.

    Raises
    ------
    ValueError
        If a key repeats, which would make the comparison silently partial.
    """
    table: Dict[str, Dict[str, Cell]] = {}
    for row in rows:
        key = str(row[vectors.KEY_COLUMN])
        if key in table:
            raise ValueError(f"{vectors.KEY_COLUMN} {key!r} appears twice")
        table[key] = {column: row[column] for column in columns if column in row}
    return table


def compare_scores(reference_path: str, candidate_path: str) -> ParityResult:
    """Compare two score vector files.

    Parameters
    ----------
    reference_path : str
        The committed vectors.
    candidate_path : str
        A candidate's output, in the same format.

    Returns
    -------
    ParityResult
        The comparison.
    """
    reference_columns, reference_rows, _ = vectors.read_scores(reference_path)
    candidate_columns, candidate_rows, _ = vectors.read_scores(candidate_path)
    table = _as_table(reference_columns, reference_rows)
    candidate = _as_table(candidate_columns, candidate_rows)
    return compare_cells(reference_columns, table, candidate)


def compare_features(reference_path: str, candidate_path: str) -> ParityResult:
    """Compare two feature matrices.

    The matrices have no row keys, so rows are compared by position and columns
    by name: a port that produced the right numbers in the wrong column order is
    the failure these files exist to catch, and comparing names makes it
    visible as a missing and an extra column rather than as numeric noise.

    Parameters
    ----------
    reference_path : str
        The committed ``.npz``.
    candidate_path : str
        A candidate's ``.npz``, beside its ``.meta.json``.

    Returns
    -------
    ParityResult
        The comparison.

    Raises
    ------
    ValueError
        If the two have different row counts, since positional comparison would
        then be meaningless.
    """
    reference_matrix, reference_names, _ = vectors.read_features(reference_path)
    candidate_matrix, candidate_names, _ = vectors.read_features(candidate_path)
    if reference_matrix.shape[0] != candidate_matrix.shape[0]:
        raise ValueError(
            f"{reference_matrix.shape[0]} reference rows but "
            f"{candidate_matrix.shape[0]} candidate rows"
        )
    expected: Dict[str, Dict[str, Cell]] = {
        str(row): {
            str(name): float(reference_matrix[row][index])
            for index, name in enumerate(reference_names)
        }
        for row in range(reference_matrix.shape[0])
    }
    given: Dict[str, Dict[str, Cell]] = {
        str(row): {
            str(name): float(candidate_matrix[row][index])
            for index, name in enumerate(candidate_names)
        }
        for row in range(candidate_matrix.shape[0])
    }
    return compare_cells(reference_names, expected, given)


def compare(reference_path: str, candidate_path: str) -> ParityResult:
    """Compare two artefacts, choosing the reader from the reference's name.

    Parameters
    ----------
    reference_path : str
        The committed vectors or feature matrix.
    candidate_path : str
        The candidate's.

    Returns
    -------
    ParityResult
        The comparison.
    """
    if reference_path.endswith(FEATURES_SUFFIX):
        return compare_features(reference_path, candidate_path)
    return compare_scores(reference_path, candidate_path)


def perturb(
    rows: Sequence[Dict[str, Cell]], column: str, key: str, delta: float
) -> List[Dict[str, Cell]]:
    """Return *rows* with one cell moved, for testing the comparison itself.

    A comparison helper that reports nothing is indistinguishable from one that
    works, so the tests need a way to introduce a known divergence and check it
    comes back. Kept here rather than in the test so the shape of a perturbation
    is defined once.

    Parameters
    ----------
    rows : Sequence[dict]
        Rows to copy.
    column : str
        Column to change.
    key : str
        ``ref_id`` of the row to change.
    delta : float
        Added to the cell. A refusal cell is left alone.

    Returns
    -------
    list of dict
        Copied rows, one cell changed.

    Raises
    ------
    KeyError
        If *key* is not present.
    """
    copied = [dict(row) for row in rows]
    for row in copied:
        if row[vectors.KEY_COLUMN] == key:
            value = row[column]
            if not isinstance(value, str):
                row[column] = float(value) + delta
            return copied
    raise KeyError(key)


def main(argv: Optional[List[str]] = None) -> int:
    """Compare two artefacts and print the report.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments.

    Returns
    -------
    int
        ``0`` when nothing is structurally different, ``1`` otherwise. Numeric
        divergence alone never fails: the tolerance is the port's to set.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("reference", help="a committed vector file or .npz")
    parser.add_argument("candidate", help="the output to compare against it")
    parser.add_argument(
        "--quiet",
        action="store_true",
        help="print only the summary line",
    )
    args = parser.parse_args(argv)

    for path in (args.reference, args.candidate):
        if not os.path.isfile(path):
            sys.stderr.write(f"no such file: {path}\n")
            return 2
    result = compare(args.reference, args.candidate)
    if not args.quiet:
        report = result.report()
        if report:
            sys.stdout.write(report + "\n")
    sys.stdout.write(
        f"{len(result.columns)} columns, max_abs {result.max_abs:.3e}, "
        f"max_rel {result.max_rel:.3e}, "
        f"{result.structural} structural differences\n"
    )
    return 1 if result.structural else 0


if __name__ == "__main__":
    sys.exit(main())
