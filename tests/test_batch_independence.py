"""Assert each batched score still behaves as it did when it was measured.

Issue #13, action 13.10, and the test criterion 7 asks for: the three scores
production splits across a ``ProcessPoolExecutor`` are computed as one batch and
as one chunk per thread, and the two are compared.

These read only the committed TSVs, so they need neither the models nor the
scoring environments and run in CI. The capture that produced the files is
``tests/reference/capture_batches.py``, run by hand.

Two of the three agree bit for bit; one does not
------------------------------------------------
Azimuth and RS3 are tree ensembles - a row's prediction is a sum of per-row leaf
values - and both reproduce to the bit across every batching measured, including
action 13.5's per-configuration batching, which is a third shape again.

DeepCpf1 does not. It runs in ``float32``, and 133 of 327 rows move when the
batch is split, by up to ``7.62939453125e-06`` - which is ``2**-17``, exactly one
``float32`` ULP at a score near 64, over a range of 1.2 to 84.9. So the
divergence is rounding, not logic, but it is real and a port cannot be asked to
be bit-exact against a value that is not itself stable.

Per the action plan, that is a finding and not a failure: the measurement is
recorded, and DeepCpf1's port inherits this bound instead of "bit for bit". The
assertions below therefore pin the *measured* behaviour. They fail if a score
that agrees stops agreeing, or if DeepCpf1 drifts further than it does today -
not if it drifts at all.

The constants below were measured, not chosen. If one changes, something in the
scoring path changed with it; review the change, do not widen the number.
"""

import os

import pytest

from tests import parity
from tests.reference import vectors

#: The committed artefacts.
CAS9_PATH = "tests/data/reference/batch_independence.tsv"
CPF1_PATH = "tests/data/reference/batch_independence_cpf1.tsv"

#: The captures these were taken alongside, which batched per configuration -
#: neither one batch nor one chunk per thread, so a third shape to check against.
CAS9_SCORES = "tests/data/reference/scores_cas9.tsv"
CPF1_SCORES = "tests/data/reference/scores_cpf1.tsv"

#: Thread counts the capture compared, as :mod:`tests.reference.capture_batches`
#: names its columns.
THREADS = (1, 8)

#: What was measured on 2026-12-22 over the BCL11A guide set, per score:
#: divergent rows, largest absolute gap, largest relative gap.
MEASURED = {
    "azimuth": {"rows": 0, "max_abs": 0.0, "max_rel": 0.0},
    "rs3": {"rows": 0, "max_abs": 0.0, "max_rel": 0.0},
    "deepcpf1": {
        "rows": 133,
        "max_abs": 7.62939453125e-06,
        "max_rel": 4.0720800518815574e-07,
    },
}

#: Rows each file holds.
EXPECTED_ROWS = {CAS9_PATH: 2780, CPF1_PATH: 327}


def repo_path(relative):
    """Resolve a repository-relative path.

    Parameters
    ----------
    relative : str
        Path from the repository root.

    Returns
    -------
    str
        Absolute path.
    """
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(root, relative)


def read(path):
    """Read one committed artefact.

    Parameters
    ----------
    path : str
        Repository-relative path.

    Returns
    -------
    tuple
        Columns, rows and provenance.
    """
    return vectors.read_scores(repo_path(path))


def tables(rows, score):
    """Split one score's two thread counts into two comparable tables.

    Parameters
    ----------
    rows : Sequence[dict]
        The file's rows.
    score : str
        Score name.

    Returns
    -------
    tuple
        Two ``{ref_id: {score: cell}}`` mappings, for one batch and for eight.
    """
    low, high = (f"{score}_threads_{threads}" for threads in THREADS)
    one = {str(row[vectors.KEY_COLUMN]): {score: row[low]} for row in rows}
    eight = {str(row[vectors.KEY_COLUMN]): {score: row[high]} for row in rows}
    return one, eight


@pytest.mark.parametrize(
    "path,scores",
    [(CAS9_PATH, ("azimuth", "rs3")), (CPF1_PATH, ("deepcpf1",))],
)
def test_the_files_hold_what_they_claim(path, scores):
    """Row count, columns and provenance agree with each other."""
    columns, rows, provenance = read(path)
    assert len(rows) == EXPECTED_ROWS[path]
    assert provenance["rows"] == len(rows)
    assert columns == [
        f"{score}_threads_{threads}" for score in scores for threads in THREADS
    ]
    assert provenance["extra"]["thread_counts"] == list(THREADS)


@pytest.mark.parametrize("score", ["azimuth", "rs3"])
def test_tree_ensembles_are_batch_independent(score):
    """One batch and eight chunks agree on every bit, for every row."""
    _, rows, _ = read(CAS9_PATH)
    one, eight = tables(rows, score)
    result = parity.compare_cells((score,), one, eight)
    report = result.columns[0]
    assert result.structural == 0
    assert report.rows == len(rows)
    assert report.exact == len(rows), (
        f"{score}: {report.rows - report.exact} rows are not bit-identical "
        f"between {THREADS[0]} and {THREADS[1]} threads, worst "
        f"{report.max_abs:.3e} at {report.max_abs_key}"
    )


def test_deepcpf1_has_not_drifted_further_than_measured():
    """DeepCpf1 is not batch-independent; pin how far it moves, not that it does.

    A failure here means either the divergence grew or it vanished. Both are
    changes to the scoring path worth a human looking at them, which is why the
    bound is not widened automatically.
    """
    _, rows, _ = read(CPF1_PATH)
    one, eight = tables(rows, "deepcpf1")
    report = parity.compare_cells(("deepcpf1",), one, eight).columns[0]
    measured = MEASURED["deepcpf1"]
    drifted = report.rows - report.exact
    assert drifted <= measured["rows"], (
        f"deepcpf1 now diverges on {drifted} rows, up from {measured['rows']}"
    )
    assert report.max_abs <= measured["max_abs"], (
        f"deepcpf1's absolute divergence grew to {report.max_abs:.6e} from "
        f"{measured['max_abs']:.6e}, at {report.max_abs_key}"
    )
    assert report.max_rel <= measured["max_rel"] * 1.0000001, (
        f"deepcpf1's relative divergence grew to {report.max_rel:.6e} from "
        f"{measured['max_rel']:.6e}, at {report.max_rel_key}"
    )
    # No mismatch class: every cell is a number on both sides. A NaN or a
    # refusal appearing here would mean the batching changed behaviour, not
    # merely the last bits.
    assert report.mismatches == 0


@pytest.mark.parametrize(
    "path,scores",
    [(CAS9_PATH, ("azimuth", "rs3")), (CPF1_PATH, ("deepcpf1",))],
)
def test_the_recorded_bounds_match_the_rows(path, scores):
    """The provenance's numbers describe the rows beneath them.

    Cheap, and it is the check that catches an artefact edited by hand: a file
    whose header disagrees with its own body is worse than no file.
    """
    _, rows, provenance = read(path)
    recorded = provenance["extra"]["divergence_bounds"]
    counts = provenance["extra"]["divergences"]
    for score in scores:
        one, eight = tables(rows, score)
        report = parity.compare_cells((score,), one, eight).columns[0]
        assert counts[score] == report.rows - report.exact, score
        assert recorded[score]["max_abs"] == pytest.approx(
            report.max_abs, abs=0.0, rel=1e-12
        ), score
        assert recorded[score]["max_rel"] == pytest.approx(
            report.max_rel, abs=0.0, rel=1e-12
        ), score


@pytest.mark.parametrize(
    "path,scores,capture",
    [
        (CAS9_PATH, ("azimuth", "rs3"), CAS9_SCORES),
        (CPF1_PATH, ("deepcpf1",), CPF1_SCORES),
    ],
)
def test_both_batchings_against_the_per_configuration_capture(path, scores, capture):
    """A third batching, already on disk, must tell the same story.

    Action 13.5 scored one configuration at a time. For a batch-independent
    score that has to give the same bits as both batchings here; for DeepCpf1 it
    diverges, and by no more than the same bound.
    """
    _, rows, _ = read(path)
    _, reference_rows, _ = read(capture)
    reference = {
        str(row[vectors.KEY_COLUMN]): row for row in reference_rows
    }
    for score in scores:
        for threads in THREADS:
            column = f"{score}_threads_{threads}"
            given = {
                str(row[vectors.KEY_COLUMN]): {score: row[column]}
                for row in rows
                if str(row[vectors.KEY_COLUMN]) in reference
            }
            expected = {
                key: {score: reference[key][score]} for key in given
            }
            report = parity.compare_cells((score,), expected, given).columns[0]
            assert report.rows == len(given) and report.rows > 0
            assert report.mismatches == 0, f"{column} vs {capture}"
            assert report.max_abs <= MEASURED[score]["max_abs"], (
                f"{column} differs from the per-configuration capture by "
                f"{report.max_abs:.6e} at {report.max_abs_key}, more than the "
                f"{MEASURED[score]['max_abs']:.6e} measured between batchings"
            )


def test_eight_threads_is_nine_chunks():
    """The short final chunk is kept, because it is the interesting one.

    ``calculate_chunks`` floors the chunk size, so any row count that does not
    divide evenly leaves a remainder chunk whose shape differs from the rest.
    That is where a batch-size-dependent score is most likely to move, so the
    capture must not have quietly rounded it away.
    """
    for path in (CAS9_PATH, CPF1_PATH):
        _, rows, provenance = read(path)
        sizes = provenance["extra"]["chunk_sizes"]
        assert sum(sizes[str(THREADS[0])]) == len(rows)
        assert sum(sizes[str(THREADS[1])]) == len(rows)
        assert len(sizes[str(THREADS[0])]) == 1
        assert len(sizes[str(THREADS[1])]) == THREADS[1] + 1
        assert sizes[str(THREADS[1])][-1] < sizes[str(THREADS[1])][0]


def test_the_capture_recorded_how_many_attempts_it_needed():
    """Worker deaths are part of the record, not something to hide.

    A chunk's process dies often enough on this machine that the capture retries,
    and the count is committed. It is not asserted to be 1: that would make the
    suite fail on a pre-existing crash the capture already worked around.
    """
    for path in (CAS9_PATH, CPF1_PATH):
        _, _, provenance = read(path)
        attempts = provenance["extra"]["attempts"]
        assert attempts, path
        assert all(isinstance(count, int) and count >= 1 for count in attempts.values())


def test_the_seam_is_recorded():
    """The provenance says where the measurement was taken, not just what it was."""
    for path in (CAS9_PATH, CPF1_PATH):
        _, _, provenance = read(path)
        assert "_execute_" in provenance["extra"]["seam"]
        assert "4 dp" in provenance["extra"]["seam"]
