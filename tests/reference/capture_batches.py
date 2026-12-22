"""Capture each batched score at one batch and at eight, to pin batch independence.

Issue #13, action 13.10. Run once, by hand, in ``crisprhawk-dev``::

    conda run -n crisprhawk-dev python -m tests.reference.capture_batches

Azimuth, RS3 and DeepCpf1 are the three scores production splits across a
``ProcessPoolExecutor``. ``calculate_chunks`` (``utils.py:372``) cuts the guide
list into one chunk per thread, and each chunk is handed to its scorer as a
batch, so the number of threads decides the shape of every matrix the models
predict over. A row's score must not depend on that. This capture measures
whether it does, before any port exists to inherit the answer.

Where the measurement is taken
------------------------------
At the ``_execute_azimuth`` / ``_execute_rs3`` / ``_execute_deepcpf1`` seam,
which takes the chunk list and returns ``List[float]``. Going through
``azimuth_score`` instead would compare values that ``Guide.azimuth_score`` has
already pushed through ``round(value, 4)`` and ``str``, which would pass while
hiding a divergence of 5e-5 - four orders of magnitude above anything worth
calling a divergence here.

Eight threads is nine chunks
----------------------------
``calculate_chunks`` computes ``chunk_size = max(1, size // threads)`` and then
steps ``range(0, size, chunk_size)``, so any size that does not divide evenly
leaves a short final chunk: 2,780 rows at 8 threads is nine chunks of
347, 347, ..., 347, 4. The short chunk is the interesting one - it is the batch
whose shape differs most from the rest - so the asymmetry is kept rather than
worked around, and the chunk sizes go into the provenance.

What is committed
-----------------
Both columns, per score, so a future port can be checked against today's numbers
and not merely against itself. Two files, split on applicability exactly as
action 13.5 split its three: the Cas9 efficiency scores and DeepCpf1 apply to
disjoint sets of guides, and a single table would need an inapplicable sentinel
in most of its cells.

``batch_independence.tsv``
    Azimuth and RS3 at both batchings, over the 2,780 Cas9 guides with a 30 nt
    context. ``cas9_ngg_21`` is excluded: both scorers raise on a 31-mer, and
    ``_execute_azimuth`` turns a raising chunk into a process exit rather than a
    refusal cell, so including those guides would abort the capture instead of
    recording anything.
``batch_independence_cpf1.tsv``
    DeepCpf1 at both batchings, over the 327 Cas12a guides.

A third batching is already on disk. Action 13.5 computed these same scores one
configuration at a time, which is neither one batch nor eight, and the test
compares against it too - so the pin covers three batchings, not two, and also
checks that the ``_execute_*`` seam agrees with calling the scorer directly.
"""

import argparse
import os
import sys
from time import time
from typing import Dict, List, Optional, Sequence, Tuple, Union

from crisprhawk.guide import Guide
from crisprhawk.scoring import (
    _execute_azimuth,
    _execute_deepcpf1,
    _execute_rs3,
    _extract_guide_sequences,
)
from crisprhawk.utils import calculate_chunks

from . import fingerprint_models, vectors
from .capture_scores import CPF1_SYSTEM, cas_system_of, load_pairs
from .guides import CONFIGS, repo_root

#: Where the two files go, relative to the repository root.
CAS9_BATCHES = "tests/data/reference/batch_independence.tsv"
CPF1_BATCHES = "tests/data/reference/batch_independence_cpf1.tsv"

#: Thread counts to compare. One is a single batch over every row; eight is what
#: criterion 7 names, and what a machine with eight cores would do by default.
THREAD_COUNTS: Tuple[int, int] = (1, 8)

#: Context length the Cas9 efficiency scorers require. A guide whose context is
#: any other length makes them raise, and `_execute_azimuth` escalates a raising
#: chunk to a process exit.
CAS9_CONTEXT = 30

#: How many times a batching is retried before the capture gives up. Needed
#: because RS3 kills its workers: see this module's docstring.
MAX_ATTEMPTS = 20


def column_name(score: str, threads: int) -> str:
    """Name the column holding *score* computed with *threads* threads.

    Parameters
    ----------
    score : str
        Score name.
    threads : int
        Thread count.

    Returns
    -------
    str
        The column name.
    """
    return f"{score}_threads_{threads}"


def applicable(
    pairs: Dict[str, List[Tuple[str, Guide]]], cpf1: bool
) -> Tuple[List[str], List[str]]:
    """Select the guides one family of scores can be run over.

    Parameters
    ----------
    pairs : dict
        Configuration name to its (row key, guide) pairs.
    cpf1 : bool
        Select the Cas12a guides rather than the Cas9 ones.

    Returns
    -------
    tuple
        Row keys and their contexts, aligned, in guide-set order.
    """
    keys: List[str] = []
    contexts: List[str] = []
    for config in CONFIGS:
        is_cpf1 = cas_system_of(config) == CPF1_SYSTEM
        if is_cpf1 != cpf1:
            continue
        guides = [guide for _, guide in pairs[config.name]]
        extracted = _extract_guide_sequences(guides)
        for (key, _), context in zip(pairs[config.name], extracted):
            if not cpf1 and len(context) != CAS9_CONTEXT:
                continue
            keys.append(key)
            contexts.append(context)
    return keys, contexts


def chunk_sizes(contexts: Sequence[str], threads: int) -> List[int]:
    """Report the chunk shape *threads* produces over *contexts*.

    Parameters
    ----------
    contexts : Sequence[str]
        The sequences being scored.
    threads : int
        Thread count.

    Returns
    -------
    list of int
        One size per chunk, in order.
    """
    return [len(chunk) for _, chunk in calculate_chunks(list(contexts), threads)]


def score_at(
    score: str,
    contexts: Sequence[str],
    threads: int,
    verbose: bool,
    attempts: int = MAX_ATTEMPTS,
) -> Tuple[List[float], int]:
    """Compute one score over *contexts* with *threads* threads.

    ``debug=True`` is passed to the executor on purpose. It is the flag
    ``crisprhawk search --debug`` sets, and it is the difference between
    ``exception_handler`` raising and calling ``sys.exit``: without it a worker
    that dies takes the whole capture with it and nothing can be recorded. The
    seam is production's either way.

    A dead worker is retried rather than fatal, and the number of attempts is
    returned so the provenance can record it. RS3 at eight workers needs several:
    see this module's docstring.

    Parameters
    ----------
    score : str
        ``azimuth``, ``rs3`` or ``deepcpf1``.
    contexts : Sequence[str]
        The sequences to score.
    threads : int
        Thread count, which decides the chunking.
    verbose : bool
        Print a timing line.
    attempts : int, optional
        How many times to try before giving up.

    Returns
    -------
    tuple
        One score per context in input order, and the attempts it took.

    Raises
    ------
    KeyError
        If *score* is not one of the three batched scores.
    RuntimeError
        If every attempt failed, or a run returned the wrong number of values.
    """
    executors = {
        "azimuth": _execute_azimuth,
        "rs3": _execute_rs3,
        "deepcpf1": _execute_deepcpf1,
    }
    execute = executors[score]
    chunks = calculate_chunks(list(contexts), threads)
    sizes = [len(chunk) for _, chunk in chunks]
    shape = f"{len(chunks)} chunks" + (
        f" of {sizes[0]}" if len(set(sizes)) == 1 else f", last {sizes[-1]}"
    )
    started = time()
    last: Optional[BaseException] = None
    for attempt in range(1, attempts + 1):
        try:
            values: List[float] = execute(chunks, len(contexts), threads, True)
        except BaseException as error:  # noqa: BLE001 - a dead worker is data
            last = error
            if verbose:
                sys.stdout.write(
                    f"      {score} at {threads} thread(s): attempt {attempt} "
                    f"failed with {type(error).__name__}\n"
                )
            continue
        if len(values) != len(contexts):
            raise RuntimeError(
                f"{score} returned {len(values)} values for {len(contexts)} guides"
            )
        if verbose:
            sys.stdout.write(
                f"      {score} at {threads} thread(s): {len(values)} rows, "
                f"{shape}, {attempt} attempt(s) ({time() - started:.1f}s)\n"
            )
        return values, attempt
    raise RuntimeError(
        f"{score} at {threads} threads failed {attempts} times; last error: "
        f"{type(last).__name__}: {last}"
    )


def capture_family(
    scores: Sequence[str],
    keys: Sequence[str],
    contexts: Sequence[str],
    verbose: bool,
) -> Tuple[
    List[Dict[str, Union[float, str]]], Dict[str, List[int]], Dict[str, int]
]:
    """Compute every score of one family at every thread count.

    Parameters
    ----------
    scores : Sequence[str]
        Scores to compute.
    keys : Sequence[str]
        Row keys, aligned to *contexts*.
    contexts : Sequence[str]
        The sequences to score.
    verbose : bool
        Print timing lines.

    Returns
    -------
    tuple
        The rows to write, the chunk shape per thread count, and how many
        attempts each column needed.
    """
    computed: Dict[str, List[float]] = {}
    attempts: Dict[str, int] = {}
    for score in scores:
        for threads in THREAD_COUNTS:
            column = column_name(score, threads)
            computed[column], attempts[column] = score_at(
                score, contexts, threads, verbose
            )
    rows: List[Dict[str, Union[float, str]]] = []
    for index, key in enumerate(keys):
        row: Dict[str, Union[float, str]] = {vectors.KEY_COLUMN: key}
        for column, values in computed.items():
            row[column] = values[index]
        rows.append(row)
    shapes = {
        str(threads): chunk_sizes(contexts, threads) for threads in THREAD_COUNTS
    }
    return rows, shapes, attempts


def divergences(
    rows: Sequence[Dict[str, Union[float, str]]], score: str
) -> List[Tuple[str, float, float]]:
    """Find the rows where a score's two batchings disagree.

    Parameters
    ----------
    rows : Sequence[dict]
        The captured rows.
    score : str
        Score name.

    Returns
    -------
    list of tuple
        ``(ref_id, one_batch, eight_batches)`` per disagreeing row.
    """
    low, high = (column_name(score, threads) for threads in THREAD_COUNTS)
    found = []
    for row in rows:
        if not vectors.same_cell(row[low], row[high]):
            found.append((str(row[vectors.KEY_COLUMN]), row[low], row[high]))
    return found  # type: ignore[return-value]


def divergence_bounds(
    rows: Sequence[Dict[str, Union[float, str]]], score: str
) -> Dict[str, float]:
    """Measure how far a score's two batchings move apart.

    Recorded in the file so the pin and the data cannot drift: a test reads the
    bound it is asserting from the same artefact it is asserting about.

    Parameters
    ----------
    rows : Sequence[dict]
        The captured rows.
    score : str
        Score name.

    Returns
    -------
    dict
        ``max_abs`` and ``max_rel``, both ``0.0`` when every row agrees.
    """
    max_abs = 0.0
    max_rel = 0.0
    for _, low, high in divergences(rows, score):
        absolute = abs(float(low) - float(high))
        scale = max(abs(float(low)), abs(float(high)))
        max_abs = max(max_abs, absolute)
        max_rel = max(max_rel, absolute / scale if scale else 0.0)
    return {"max_abs": max_abs, "max_rel": max_rel}


def write_family(
    path: str,
    scores: Sequence[str],
    rows: Sequence[Dict[str, Union[float, str]]],
    shapes: Dict[str, List[int]],
    attempts: Dict[str, int],
    repo: str,
    note: str,
) -> None:
    """Write one family's file.

    Parameters
    ----------
    path : str
        Destination, relative to *repo*.
    scores : Sequence[str]
        Scores the file holds.
    rows : Sequence[dict]
        The rows.
    shapes : dict
        Chunk sizes per thread count.
    attempts : dict
        How many attempts each column needed before a run completed.
    repo : str
        Repository root.
    note : str
        A comment line describing which guides these are.
    """
    columns = [
        column_name(score, threads)
        for score in scores
        for threads in THREAD_COUNTS
    ]
    measured = {
        score: [
            {"ref_id": key, str(THREAD_COUNTS[0]): low, str(THREAD_COUNTS[1]): high}
            for key, low, high in divergences(rows, score)
        ]
        for score in scores
    }
    bounds = {score: divergence_bounds(rows, score) for score in scores}
    provenance = vectors.build_provenance(
        columns,
        len(rows),
        repo,
        extra={
            "thread_counts": list(THREAD_COUNTS),
            "chunk_sizes": shapes,
            "attempts": attempts,
            "seam": "scoring._execute_<score>, before Guide's 4 dp rounding",
            "divergences": {
                score: len(found) for score, found in measured.items()
            },
            "divergence_bounds": bounds,
            "divergent_rows": {
                score: found[:20] for score, found in measured.items() if found
            },
        },
    )
    vectors.write_scores(
        os.path.join(repo, path),
        columns,
        list(rows),
        provenance,
        notes=[
            note,
            f"Each score appears twice: computed as one batch over every row "
            f"({THREAD_COUNTS[0]} thread) and split into one chunk per thread "
            f"({THREAD_COUNTS[1]} threads). The two must agree bit for bit; "
            "extra.divergences records how many rows did not.",
        ],
    )


def main(argv: Optional[List[str]] = None) -> int:
    """Capture both batchings for the three batched scores.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments.

    Returns
    -------
    int
        Process exit status. Non-zero only when the capture itself failed; a
        measured divergence is written to the file and reported, not failed, so
        that the number can be committed and inherited.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--quiet", action="store_true", help="suppress per-batch progress"
    )
    parser.add_argument(
        "--skip-model-check",
        action="store_true",
        help="do not verify the models against models.sha256 first (not advised)",
    )
    args = parser.parse_args(argv)
    verbose = not args.quiet
    repo = repo_root()
    os.chdir(repo)

    if not args.skip_model_check and fingerprint_models.main(["--check"]) != 0:
        sys.stderr.write(
            "the models on disk do not match models.sha256; refusing to capture\n"
        )
        return 1

    pairs = load_pairs(repo)
    started = time()
    families = (
        (
            CAS9_BATCHES,
            ("azimuth", "rs3"),
            False,
            "The 2,780 Cas9 guides with a 30 nt context. cas9_ngg_21 is left "
            "out: both scorers raise on its 31-mer and _execute_azimuth turns a "
            "raising chunk into a process exit, not a refusal cell.",
        ),
        (
            CPF1_BATCHES,
            ("deepcpf1",),
            True,
            "Every Cas12a guide.",
        ),
    )
    total = 0
    for path, scores, cpf1, note in families:
        keys, contexts = applicable(pairs, cpf1)
        if verbose:
            sys.stdout.write(f"   {', '.join(scores)}: {len(keys)} guides\n")
        rows, shapes, attempts = capture_family(scores, keys, contexts, verbose)
        write_family(path, scores, rows, shapes, attempts, repo, note)
        sys.stdout.write(
            f"{len(rows)} rows x {len(scores) * len(THREAD_COUNTS)} columns -> {path}\n"
        )
        for score in scores:
            found = divergences(rows, score)
            total += len(found)
            if found:
                worst = max(
                    found, key=lambda item: abs(float(item[1]) - float(item[2]))
                )
                sys.stdout.write(
                    f"   {score}: {len(found)} of {len(rows)} rows disagree, "
                    f"worst {abs(float(worst[1]) - float(worst[2])):.3e} "
                    f"at {worst[0]}\n"
                )
            else:
                sys.stdout.write(
                    f"   {score}: all {len(rows)} rows agree bit for bit\n"
                )
            for threads in THREAD_COUNTS:
                needed = attempts[column_name(score, threads)]
                if needed > 1:
                    sys.stdout.write(
                        f"   {score} at {threads} threads needed {needed} "
                        "attempts: workers died on the earlier ones\n"
                    )
    if verbose:
        sys.stdout.write(f"   captured in {time() - started:.1f}s\n")
    if total:
        sys.stdout.write(
            f"{total} divergent rows recorded. This is a measurement, not a "
            "failure: the affected port's acceptance criterion inherits it.\n"
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
