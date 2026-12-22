"""Capture the reference vectors for the six scores computed in process.

Issue #13, action 13.5. Run once, by hand, in ``crisprhawk-dev``::

    conda run -n crisprhawk-dev python -m tests.reference.capture_scores

CRISPRon and sgDesigner are captured separately (actions 13.7 and 13.8): both
shell out to another environment, both are slow, and a failure in either should
not hold up the six that run here.

Where the values are read from
------------------------------
The score functions in ``crisprhawk.scores``, not the ``*_score`` wrappers in
``scoring.py``. Every wrapper assigns through a ``Guide`` setter, and every
setter ends ``str(round_score(value))`` - ``round(value, 4)``
(``utils.py:203``). Reading a score off a ``Guide`` would therefore throw away
everything below 5e-5 and hand back a string.

What each file holds
--------------------
Three files rather than one wide one, because a cell has to mean something. The
dispatcher computes different scores for different guides - ``scoring.py:845``
sends Cas9 one way and Cas12a another, and Elevation-on is gated on
``guidelen + len(pam) == 23 and not right`` (``:858``) - so a single table would
need an "inapplicable" sentinel in most of its cells, which is indistinguishable
at a glance from an out-of-domain ``nan``. Splitting on applicability keeps every
cell a real measurement:

``scores_cas9.tsv``
    Azimuth, RS3, PLM-CRISPR and CFD-on over every Cas9 guide.
``scores_elevationon.tsv``
    Elevation-on over the guides that pass its gate.
``scores_cpf1.tsv``
    DeepCpf1 over every Cas12a guide.

Grouping is per configuration
-----------------------------
CFD-on and Elevation-on do not score a guide on its own: ``cfdon_score`` calls
``group_guides_position`` and scores each position group against its reference
guide. Pooling the guide set's five configurations would put guides from
different searches in one group, which production never does, so each
configuration is scored as its own batch - exactly the list the dispatcher would
have received.

Azimuth, RS3, DeepCpf1 and PLM-CRISPR are per-guide, but PLM-CRISPR still has to
be batched per configuration because it loads a different protein embedding for
each Cas system.

.. warning::

   ``group_guides_position`` exists twice, in ``scoring.py:303`` and in
   ``search_guides.py:306``, with **different return shapes**: the first yields
   ``(reference, members)`` tuples, the second ``{0: reference, 1: members}``
   dicts. The one imported here is ``scoring.py``'s, because that is the one
   ``cfdon_score`` and ``elevationon_score`` use.
"""

import argparse
import os
import sys
from time import time
from typing import Callable, Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np

from crisprhawk.crisprhawk import encode_pam
from crisprhawk.guide import Guide
from crisprhawk.scores import azimuth, cfdon, deepcpf1, plmcrispr, rs3

# `elevation` is not re-exported by crisprhawk.scores, and the package has a
# subpackage of the same name, so importing it from the package would bind the
# subpackage instead of the function.
from crisprhawk.scores.crisprhawk_scores import elevation
from crisprhawk.scoring import _extract_guide_sequences, group_guides_position

from . import fingerprint_models, vectors
from .guides import CONFIGS, Config, guide_from_row, read_guides, repo_root

#: Where the three vector files go, relative to the repository root.
CAS9_SCORES = "tests/data/reference/scores_cas9.tsv"
ELEVATION_SCORES = "tests/data/reference/scores_elevationon.tsv"
CPF1_SCORES = "tests/data/reference/scores_cpf1.tsv"

#: Scores each file carries, in column order.
CAS9_COLUMNS = ("azimuth", "rs3", "plmcrispr", "cfdon")
ELEVATION_COLUMNS = ("elevationon",)
CPF1_COLUMNS = ("deepcpf1",)

#: Cas system identifiers, from pam.py.
CPF1_SYSTEM = 1
SPCAS9_SYSTEM = 3
XCAS9_SYSTEM = 4

#: A cell for every guide in a batch whose scorer refused the batch.
Cell = Union[float, str]


def cas_system_of(config: Config) -> int:
    """Resolve the Cas system the dispatcher would assign this configuration.

    Parameters
    ----------
    config : Config
        A guide-set configuration.

    Returns
    -------
    int
        The ``cas_system`` identifier from ``pam.py``.
    """
    system: int = encode_pam(config.pam, config.right, 0, False).cas_system
    return system


def _batch(
    name: str,
    ids: Sequence[str],
    compute: Callable[[], Iterable[float]],
    verbose: bool,
) -> Dict[str, Cell]:
    """Score one batch, recording a refusal for every row when it raises.

    A scorer is handed the whole batch, so one bad guide fails all of them - and
    that is the behaviour to record, not an error to route around. ``rs3`` on a
    21-nt spacer is the case this exists for: every row of ``cas9_ngg_21`` gets
    the same refusal, because that is exactly what production would produce.

    Parameters
    ----------
    name : str
        Score name, for the progress line.
    ids : Sequence[str]
        Row keys, aligned to what *compute* returns.
    compute : callable
        Takes no arguments and returns one float per id.
    verbose : bool
        Print a timing line.

    Returns
    -------
    dict
        Row key to cell.
    """
    start = time()
    try:
        values = list(compute())
    except Exception as error:  # noqa: BLE001 - the refusal is the measurement
        if verbose:
            sys.stdout.write(
                f"      {name}: refused {len(ids)} rows with "
                f"{type(error).__name__} ({time() - start:.1f}s)\n"
            )
        return {key: type(error).__name__ for key in ids}
    if len(values) != len(ids):
        raise RuntimeError(
            f"{name} returned {len(values)} values for {len(ids)} guides"
        )
    if verbose:
        sys.stdout.write(f"      {name}: {len(ids)} rows ({time() - start:.1f}s)\n")
    return dict(zip(ids, (float(v) for v in values)))


def capture_cfdon(pairs: Sequence[Tuple[str, Guide]], verbose: bool) -> Dict[str, Cell]:
    """Score CFD-on exactly as ``cfdon_score`` would, group by group.

    A group with no reference guide yields ``nan`` for every member
    (``crisprhawk_scores.py:81``). Those rows are the ones a port that replaced
    ``NaN`` with ``0.0`` would get wrong, so they are recorded as ``nan`` and not
    skipped.

    Parameters
    ----------
    pairs : Sequence[(str, Guide)]
        Row keys with their guides, one configuration's worth.
    verbose : bool
        Print a timing line.

    Returns
    -------
    dict
        Row key to cell.
    """
    start = time()
    by_id = {id(guide): key for key, guide in pairs}
    cells: Dict[str, Cell] = {}
    groups = group_guides_position([guide for _, guide in pairs], False)
    orphans = 0
    for reference, members in groups.values():
        if reference is None:
            orphans += 1
        values = cfdon(reference, members, False)
        for guide, value in zip(members, values):
            cells[by_id[id(guide)]] = float(value)
    if verbose:
        sys.stdout.write(
            f"      cfdon: {len(cells)} rows in {len(groups)} groups, "
            f"{orphans} groups with no reference guide ({time() - start:.1f}s)\n"
        )
    return cells


def capture_elevationon(
    pairs: Sequence[Tuple[str, Guide]], verbose: bool
) -> Dict[str, Cell]:
    """Score Elevation-on exactly as ``elevationon`` would.

    ``elevationon`` assigns through ``Guide`` setters and so rounds; this calls
    the underlying ``elevation`` once with every wildtype/offtarget pair the
    function would have built. One call matters: ``Predict()`` loads 109 MB of
    pickles on construction and ``elevation`` constructs it afresh each time.

    Parameters
    ----------
    pairs : Sequence[(str, Guide)]
        Row keys with their guides, one configuration's worth.
    verbose : bool
        Print a timing line.

    Returns
    -------
    dict
        Row key to cell.
    """
    start = time()
    by_id = {id(guide): key for key, guide in pairs}
    groups = group_guides_position([guide for _, guide in pairs], False)
    wildtype: List[Guide] = []
    offtarget: List[Guide] = []
    orphan: List[Guide] = []
    for reference, members in groups.values():
        if reference:
            wildtype.extend([reference] * len(members))
            offtarget.extend(members)
        else:
            orphan.extend(members)
    cells: Dict[str, Cell] = {by_id[id(guide)]: float("nan") for guide in orphan}
    if offtarget:
        scores = elevation(
            [guide.guidepam.upper() for guide in wildtype],
            [guide.guidepam.upper() for guide in offtarget],
        )
        if len(scores) != len(offtarget):
            raise RuntimeError(
                f"elevation returned {len(scores)} values for {len(offtarget)} pairs"
            )
        for guide, value in zip(offtarget, scores):
            cells[by_id[id(guide)]] = float(value)
    if verbose:
        sys.stdout.write(
            f"      elevationon: {len(cells)} rows, {len(orphan)} rows in groups "
            f"with no reference guide ({time() - start:.1f}s)\n"
        )
    return cells


def capture_config(
    config: Config, pairs: Sequence[Tuple[str, Guide]], verbose: bool
) -> Dict[str, Dict[str, Cell]]:
    """Capture every score that applies to one configuration.

    Parameters
    ----------
    config : Config
        The configuration.
    pairs : Sequence[(str, Guide)]
        Its rows, as (key, guide).
    verbose : bool
        Print progress.

    Returns
    -------
    dict
        Score name to {row key: cell}.
    """
    system = cas_system_of(config)
    ids = [key for key, _ in pairs]
    guides = [guide for _, guide in pairs]
    gated = config.guidelen + len(config.pam) == 23 and not config.right
    if verbose:
        sys.stdout.write(
            f"   {config.name}: {len(pairs)} guides, cas_system={system}, "
            f"elevation gate {'open' if gated else 'closed'}\n"
        )
    captured: Dict[str, Dict[str, Cell]] = {}
    # the production extractor, not a reimplementation of its slice: a change to
    # scoring.py:65 must show up here rather than be silently reproduced
    contexts = _extract_guide_sequences(guides)
    if system == CPF1_SYSTEM:
        captured["deepcpf1"] = _batch(
            "deepcpf1", ids, lambda: deepcpf1(contexts), verbose
        )
        return captured
    captured["azimuth"] = _batch(
        "azimuth", ids, lambda: azimuth(np.array(contexts)), verbose
    )
    captured["rs3"] = _batch("rs3", ids, lambda: rs3(contexts), verbose)
    guidepams = [guide.guidepam for guide in guides]
    captured["plmcrispr"] = _batch(
        "plmcrispr", ids, lambda: plmcrispr(guidepams, system), verbose
    )
    captured["cfdon"] = capture_cfdon(pairs, verbose)
    if gated:
        captured["elevationon"] = capture_elevationon(pairs, verbose)
    return captured


def load_pairs(repo: str) -> Dict[str, List[Tuple[str, Guide]]]:
    """Rebuild the guide set, grouped by configuration.

    Parameters
    ----------
    repo : str
        Repository root.

    Returns
    -------
    dict
        Configuration name to its (key, guide) pairs, in file order.
    """
    rows = read_guides(os.path.join(repo, "tests/data/reference/guides.tsv"))
    pairs: Dict[str, List[Tuple[str, Guide]]] = {c.name: [] for c in CONFIGS}
    for row in rows:
        pairs[row["config"]].append((row["ref_id"], guide_from_row(row)))
    return pairs


def rows_for(
    keys: Sequence[str], columns: Sequence[str], captured: Dict[str, Dict[str, Cell]]
) -> List[Dict[str, Cell]]:
    """Assemble vector-file rows from the captured cells.

    Parameters
    ----------
    keys : Sequence[str]
        Row keys, in the order they should be written.
    columns : Sequence[str]
        Score columns the file carries.
    captured : dict
        Score name to {row key: cell}.

    Returns
    -------
    list of dict
        One row per key.

    Raises
    ------
    KeyError
        If a score has no cell for a key, which would mean a batch was lost.
    """
    rows = []
    for key in keys:
        row: Dict[str, Cell] = {vectors.KEY_COLUMN: key}
        for column in columns:
            row[column] = captured[column][key]
        rows.append(row)
    return rows


def main(argv: Optional[List[str]] = None) -> int:
    """Capture the six in-process score vectors.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments.

    Returns
    -------
    int
        Process exit status.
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

    # A capture made against different model files is not comparable to one made
    # against these, so the manifest is checked before anything is computed.
    # prepare_scoring_models() is deliberately never called: a capture that
    # quietly downloaded a different model would be worse than no capture.
    if not args.skip_model_check:
        if fingerprint_models.main(["--check"]) != 0:
            sys.stderr.write(
                "the models on disk do not match models.sha256; refusing to capture\n"
            )
            return 1

    pairs = load_pairs(repo)
    captured: Dict[str, Dict[str, Cell]] = {}
    started = time()
    for config in CONFIGS:
        for score, cells in capture_config(config, pairs[config.name], verbose).items():
            captured.setdefault(score, {}).update(cells)
    if verbose:
        sys.stdout.write(f"   all configurations in {time() - started:.1f}s\n")

    cas9_keys = [
        key
        for config in CONFIGS
        if cas_system_of(config) != CPF1_SYSTEM
        for key, _ in pairs[config.name]
    ]
    cpf1_keys = [
        key
        for config in CONFIGS
        if cas_system_of(config) == CPF1_SYSTEM
        for key, _ in pairs[config.name]
    ]
    elevation_keys = [
        key
        for config in CONFIGS
        if config.guidelen + len(config.pam) == 23 and not config.right
        for key, _ in pairs[config.name]
    ]
    for path, columns, keys, note in (
        (
            CAS9_SCORES,
            CAS9_COLUMNS,
            cas9_keys,
            "Every Cas9 guide. azimuth and rs3 refuse a context that is not 30 nt, "
            "so cas9_ngg_21 carries a refusal in both columns.",
        ),
        (
            ELEVATION_SCORES,
            ELEVATION_COLUMNS,
            elevation_keys,
            "The guides that pass the Elevation gate at scoring.py:858.",
        ),
        (CPF1_SCORES, CPF1_COLUMNS, cpf1_keys, "Every Cas12a guide."),
    ):
        rows = rows_for(keys, columns, captured)
        provenance = vectors.build_provenance(list(columns), len(rows), repo)
        vectors.write_scores(path, list(columns), rows, provenance, notes=[note])
        sys.stdout.write(f"{len(rows)} rows x {len(columns)} scores -> {path}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
