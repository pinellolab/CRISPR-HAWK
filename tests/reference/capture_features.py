"""Capture the feature matrices Azimuth and RS3 compute before they predict.

Issue #13, action 13.6. Run in ``crisprhawk-dev``, after ``capture_scores``::

    conda run -n crisprhawk-dev python -m tests.reference.capture_features

Why the scores are not a sufficient oracle
------------------------------------------
Both models are a featuriser followed by a tree ensemble, and the featuriser is
where a port will go wrong. A permuted feature order does not raise: it produces
a plausible number for every guide. The committed **column names** are what
catches it, and both libraries lay their columns out in an order nobody would
guess:

* Azimuth's one-hot columns run ``A_0, T_0, C_0, G_0, A_1, ...`` - **ATCG**.
* ``sglearn``'s run ``GC content, A, C, T, G, AA, AC, AT, ...`` - **ACTG**, and
  it matches them by name through a DataFrame, so a NumPy port assembling
  columns in ``ACGT`` would score every guide plausibly and wrongly.

Neither order is alphabetical and the two differ from each other.

What is captured
----------------
Only the guides whose context is 30 nt - the length both featurisers accept.
``cas9_ngg_21``'s 463 rows are excluded because they have no features of the
right width to store: Azimuth's featuriser does run on a 31-mer, but it emits
647 columns, which is why ``model.predict`` raises there. That width is recorded
in the provenance rather than stored, since a matrix cannot be ragged.

Each matrix is checked against the scores
-----------------------------------------
After capture, the model is asked to predict from the captured matrix and the
result is compared against ``scores_cas9.tsv``. That ties the two artefacts
together: a feature matrix that does not reproduce the recorded score is not the
matrix that score came from, and would be a useless oracle.
"""

import argparse
import copy
import math
import os
import pickle
import sys
from time import time
from typing import Any, Dict, List, Optional, Sequence, Tuple

import numpy as np
import pandas

from crisprhawk.guide import Guide
from crisprhawk.scoring import _extract_guide_sequences
from crisprhawk.scores.azimuth import util as azimuth_util
from crisprhawk.scores.azimuth.features import featurization
from crisprhawk.utils import suppress_stderr, suppress_stdout

from . import fingerprint_models, vectors
from .capture_scores import CAS9_SCORES, CPF1_SYSTEM, cas_system_of, load_pairs
from .guides import CONFIGS, repo_root

#: Where the archives go, relative to the repository root.
AZIMUTH_FEATURES = "tests/data/reference/features_azimuth.npz"
RS3_FEATURES = "tests/data/reference/features_rs3.npz"

#: Context length both featurisers accept.
CONTEXT_LENGTH = 30

#: Widths the two featurisers must produce. Asserted rather than recorded, so a
#: surprise is a failure instead of a quietly different oracle.
AZIMUTH_WIDTH = 627
RS3_WIDTH = 632

#: Model Azimuth's predict() selects when aa_cut and percent_peptide are None,
#: which is how scoring.py always calls it.
AZIMUTH_MODEL = "V3_model_nopos.pickle"

#: predict() overrides the pickle's own V before featurising.
AZIMUTH_V = 2

#: Tolerance when checking a captured matrix against the captured scores. The
#: comparison is a float32-free float64 path through the same estimator, so it
#: should be exact; this allows only for a last-bit difference.
PREDICTION_TOLERANCE = 1e-12


def azimuth_model_dir() -> str:
    """Return the directory holding Azimuth's pickled models.

    ``crisprhawk.scores.azimuth`` resolves to the *function* of that name, not
    the subpackage - ``scores/__init__.py`` re-exports it and shadows the
    directory - so the path is taken from a module inside the subpackage rather
    than from the subpackage itself.

    Returns
    -------
    str
        Absolute path to ``azimuth/saved_models``.
    """
    return os.path.join(os.path.dirname(azimuth_util.__file__), "saved_models")


def azimuth_features(
    contexts: Sequence[str],
) -> Tuple[np.ndarray, List[str], Any, Dict[str, Any]]:
    """Featurise *contexts* exactly as ``model_comparison.predict`` does.

    This reproduces the two lines ``predict()`` runs between loading the pickle
    and calling the estimator (``model_comparison.py:507``), with the same
    ``pam_audit=False, length_audit=False`` defaults ``scoring.py`` relies on.

    Parameters
    ----------
    contexts : Sequence[str]
        30-nt contexts.

    Returns
    -------
    tuple
        The matrix, the column names, the estimator, and the learn options the
        featurisation ran under.
    """
    with open(os.path.join(azimuth_model_dir(), AZIMUTH_MODEL), "rb") as handle:
        model, learn_options = pickle.load(handle)
    # deep-copied before use: featurize_data takes the dict from the pickle and
    # is free to add to it, and a mutated copy would make a second capture in the
    # same process disagree with the first
    options = copy.deepcopy(learn_options)
    options["V"] = AZIMUTH_V
    frame = pandas.DataFrame(
        columns=["30mer", "Strand"],
        data=list(zip(contexts, ["NA"] * len(contexts))),
    )
    position = pandas.DataFrame(
        columns=["Percent Peptide", "Amino Acid Cut position"],
        data=list(zip(np.full(len(contexts), -1.0), np.full(len(contexts), -1.0))),
    )
    feature_sets = featurization.featurize_data(
        frame,
        options,
        pandas.DataFrame(),
        position,
        pam_audit=False,
        length_audit=False,
    )
    inputs, _, _, names = azimuth_util.concatenate_feature_sets(feature_sets)
    return np.asarray(inputs, dtype=np.float64), list(names), model, options


def rs3_features(contexts: Sequence[str]) -> Tuple[np.ndarray, List[str], Any]:
    """Featurise *contexts* exactly as ``rs3.seq.predict_seq`` does.

    Parameters
    ----------
    contexts : Sequence[str]
        30-nt contexts.

    Returns
    -------
    tuple
        The matrix, the column names, and the estimator.
    """
    from rs3.seq import featurize_context, load_seq_model

    with suppress_stdout(), suppress_stderr():
        frame = featurize_context(contexts, sequence_tracr="Hsu2013")
        model = load_seq_model()
    return np.asarray(frame.to_numpy(), dtype=np.float64), frame.columns.tolist(), model


def recorded_scores(repo: str, column: str) -> Dict[str, float]:
    """Read one score column from the captured Cas9 vectors.

    Parameters
    ----------
    repo : str
        Repository root.
    column : str
        Score name.

    Returns
    -------
    dict
        Row key to value, refusals and NaN excluded.
    """
    _, rows, _ = vectors.read_scores(os.path.join(repo, CAS9_SCORES))
    scores: Dict[str, float] = {}
    for row in rows:
        value = row[column]
        if isinstance(value, str) or math.isnan(value):
            continue  # a refusal or an out-of-domain row has no matrix to check
        scores[str(row[vectors.KEY_COLUMN])] = float(value)
    return scores


def check_against_scores(
    name: str,
    keys: Sequence[str],
    predictions: Sequence[float],
    recorded: Dict[str, float],
) -> None:
    """Assert a captured matrix reproduces the captured scores.

    Parameters
    ----------
    name : str
        Score name, for the message.
    keys : Sequence[str]
        Row keys, aligned to *predictions*.
    predictions : Sequence[float]
        What the estimator produced from the captured matrix.
    recorded : dict
        Row key to the value in the score vector file.

    Raises
    ------
    RuntimeError
        If any row disagrees by more than :data:`PREDICTION_TOLERANCE`.
    """
    worst_key, worst = "", 0.0
    for key, predicted in zip(keys, predictions):
        if key not in recorded:
            raise RuntimeError(f"{name}: {key} has no recorded score to check against")
        gap = abs(float(predicted) - recorded[key])
        if gap > worst:
            worst_key, worst = key, gap
    if worst > PREDICTION_TOLERANCE:
        raise RuntimeError(
            f"{name}: the captured matrix does not reproduce the captured scores; "
            f"worst row {worst_key} differs by {worst:g}"
        )
    sys.stdout.write(
        f"      reproduces {name} for all {len(keys)} rows "
        f"(worst divergence {worst:g})\n"
    )


def eligible(repo: str) -> List[Tuple[str, Guide]]:
    """Collect the Cas9 guides whose context is 30 nt, in guide-set order.

    Parameters
    ----------
    repo : str
        Repository root.

    Returns
    -------
    list of (str, Guide)
        Row keys with their guides.
    """
    pairs = load_pairs(repo)
    chosen: List[Tuple[str, Guide]] = []
    for config in CONFIGS:
        if cas_system_of(config) == CPF1_SYSTEM:
            continue
        rows = pairs[config.name]
        if not rows:
            continue
        contexts = _extract_guide_sequences([guide for _, guide in rows])
        if len(contexts[0]) != CONTEXT_LENGTH:
            sys.stdout.write(
                f"   {config.name}: skipped, context is {len(contexts[0])} nt\n"
            )
            continue
        chosen.extend(rows)
    return chosen


def main(argv: Optional[List[str]] = None) -> int:
    """Capture both feature matrices.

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
        "--skip-model-check",
        action="store_true",
        help="do not verify the models against models.sha256 first (not advised)",
    )
    args = parser.parse_args(argv)
    repo = repo_root()
    os.chdir(repo)
    if not args.skip_model_check and fingerprint_models.main(["--check"]) != 0:
        sys.stderr.write("models do not match models.sha256; refusing to capture\n")
        return 1

    pairs = eligible(repo)
    keys = [key for key, _ in pairs]
    contexts = _extract_guide_sequences([guide for _, guide in pairs])
    sys.stdout.write(f"   {len(keys)} guides with a {CONTEXT_LENGTH} nt context\n")

    start = time()
    matrix, names, model, options = azimuth_features(contexts)
    if matrix.shape != (len(keys), AZIMUTH_WIDTH):
        raise RuntimeError(
            f"azimuth featurisation produced {matrix.shape}, expected "
            f"({len(keys)}, {AZIMUTH_WIDTH})"
        )
    sys.stdout.write(f"      azimuth: {matrix.shape} in {time() - start:.1f}s\n")
    check_against_scores(
        "azimuth", keys, model.predict(matrix), recorded_scores(repo, "azimuth")
    )
    flags = sorted(k for k, v in options.items() if v is True)
    provenance = vectors.build_provenance(
        ["azimuth"],
        len(keys),
        repo,
        extra={
            "model": AZIMUTH_MODEL,
            "learn_options_enabled": flags,
            "order": options.get("order"),
            "V": options.get("V"),
            "pam_audit": False,
            "length_audit": False,
            "nucleotide_order": "".join(name.split("_")[0] for name in names[:4]),
            "off_geometry_width": "a 31 nt context yields 647 columns, which is "
            "why model.predict raises for cas9_ngg_21",
        },
    )
    vectors.write_features(
        os.path.join(repo, AZIMUTH_FEATURES), matrix, names, provenance
    )
    sys.stdout.write(f"{matrix.shape[0]} x {matrix.shape[1]} -> {AZIMUTH_FEATURES}\n")

    start = time()
    matrix, names, model = rs3_features(contexts)
    if matrix.shape != (len(keys), RS3_WIDTH):
        raise RuntimeError(
            f"rs3 featurisation produced {matrix.shape}, expected "
            f"({len(keys)}, {RS3_WIDTH})"
        )
    sys.stdout.write(f"      rs3: {matrix.shape} in {time() - start:.1f}s\n")
    with suppress_stdout(), suppress_stderr():
        predictions = model.predict(pandas.DataFrame(matrix, columns=names))
    check_against_scores("rs3", keys, predictions, recorded_scores(repo, "rs3"))
    provenance = vectors.build_provenance(
        ["rs3"],
        len(keys),
        repo,
        extra={
            "sequence_tracr": "Hsu2013",
            "nucleotide_order": "".join(names[1:5]),
            "tracr_columns": [name for name in names if "tracr" in name],
        },
    )
    vectors.write_features(os.path.join(repo, RS3_FEATURES), matrix, names, provenance)
    sys.stdout.write(f"{matrix.shape[0]} x {matrix.shape[1]} -> {RS3_FEATURES}\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
