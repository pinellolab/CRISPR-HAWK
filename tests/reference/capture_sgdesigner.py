"""Capture the reference vectors for sgDesigner.

Issue #13, action 13.8. Run once, by hand, in ``crisprhawk-dev``::

    conda run -n crisprhawk-dev python -m tests.reference.capture_sgdesigner

The most urgent capture of the three. ``sgdesigner-crisprhawk`` is Python 3.7.12
with ``scikit-learn 0.20.0`` and ``xgboost 0.80``, and its twelve ``.joblib``
models already fail to unpickle anywhere else - in ``crisprhawk-dev`` they raise
``No module named 'sklearn.svm.classes'``. That environment is the only place
those models still load, so the vectors have to be taken while it exists.
sgDesigner itself is only ported in v0.5.0.

What a row holds
----------------
``sgdesigner``
    The integer score production reads, via ``_load_sgdesigner_scores``.
``sgdesigner_probability``
    The second-layer logistic regression's probability, before any rounding.
``sgdesigner_svm``, ``sgdesigner_xgboost``
    The two means that are the second layer's only inputs: five SVMs over the
    scaled features, five XGBoost classifiers over the unscaled ones. A port
    whose score is wrong can be bisected against these instead of guessed at.
``sgdesigner_label``
    The classifier's own label, ``-1.0`` or ``1.0``. It is not derived from the
    probability by a 0.5 cut, so it cannot be reconstructed from the other
    columns.

``features_sgdesigner.npz`` carries the 310 features ``format_features_25.pm``
produces, with their names. These matter more here than in action 13.6: the
feature code is Perl, v0.5.0 rewrites it in Python, and this matrix is the only
thing that rewrite can be checked against. ``sgDesigner.pl`` discards the names
``get_seq_features`` returns alongside the values, so they are read back out of
the Perl module directly.

Four roundings, and why the probability is here
-----------------------------------------------
``Stacking_classification.py`` turns the probability into the published score
with ``int(p * 100 + 0.5)``, then ``(x - 30.5) / (76 - 30.5) * 100``, then
``int(x + 0.5)``; ``sgDesigner.pl`` then rounds the result a second time with
``int($x + 0.5)``. About 45 integers are reachable on this locus, so the integer
alone is a target a port can hit while its probability is off by a whole
percentage point. Both are committed: ``sgdesigner`` is the contract
``compute_sgdesigner_score`` must keep, ``sgdesigner_probability`` the contract
the stack must keep. :func:`published_score` reproduces all four steps, and the
capture asserts it maps every captured probability onto the captured integer.

.. note::

   The second rounding is not a no-op in general. ``int($x + 0.5)`` applied to an
   integer changes nothing when the integer is non-negative, but both languages
   truncate toward zero, so a score of ``-66`` leaves the Python stage and
   arrives as ``int(-65.5) = -65``. Negative scores are reachable - the
   re-normalisation maps a first-stage ``0`` to ``-67.03`` - but no guide on this
   locus falls below the first-stage value of 31, so the committed scores are all
   in ``[1, 100]`` and nothing here exercises that path. Stated as arithmetic,
   not as a measurement.

Which guides are here
---------------------
The guides sgDesigner can score. ``generate_feature`` in ``sgDesigner.pl`` walks
every ``gg`` dinucleotide of the submitted sequence and of its reverse
complement, takes the 26-mer ending three bases past it, and skips any window
that runs into the six-base ``n`` padding or contains an ``n``. For a submitted
26-mer the arithmetic admits exactly one offset - ``gg`` at positions 21-22 - so
a guide scores only if its context is exactly 26 nt, holds no ``N``, and carries
``GG`` in the last two PAM positions. Of the 3,243 Cas9 guides, 1,362 qualify:
the same 454 spacers in each of ``cas9_ngg_20``, ``xcas9_ngn_20`` and
``cas9_nrg_20``. ``cas9_ngg_21`` yields a 27-mer and none.

14 of the 454 also carry ``cc`` at offsets 3-4, which makes the antisense scan
emit a second window. Those extra rows are scored, appear in the feature file,
and are discarded by ``_load_sgdesigner_scores``, which keeps only the window
whose first 20 bases are the submitted spacer. The capture keeps the same rows
the production matcher does.

.. warning::

   Production applies no such rule, exactly as with CRISPRon:
   ``_scoring_guides_cas9`` (``scoring.py:788``) scores every Cas9 and xCas9
   guide, and ``_load_sgdesigner_scores`` raises ``RuntimeError`` when any
   submitted guide comes back unmatched, so one ineligible guide aborts the whole
   search. Measured with ``--probe``.

.. warning::

   ``compute_sgdesigner_score`` creates its working directory with
   ``tempfile.mkdtemp`` and never removes it - the ``TemporaryDirectory`` that
   would have is commented out just above. Every scored chunk of every search
   leaves one behind. This capture keeps its own directories deliberately and
   cleans them up; the production leak is a separate defect.

Grouping is per configuration
-----------------------------
Each configuration's eligible guides are submitted as one batch. Production
instead splits them into ``threads`` chunks and runs each in its own process
(``_execute_sgdesigner``), which is the sort of thing that can move a value, so
the capture checks it does not: the three configurations submit the same 454
contexts in different orders and their cells must agree.
"""

import argparse
import glob
import os
import subprocess
import sys
import tempfile
from time import time
from typing import Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from crisprhawk.guide import Guide
from crisprhawk.scores.sgdesigner import sgdesigner as sgdesigner_module
from crisprhawk.scores.sgdesigner.sgdesigner import (
    _load_sgdesigner_scores,
    _write_guides_fasta,
)
from crisprhawk.scoring import _extract_guide_sequences_sgdesigner

from . import fingerprint_models, vectors
from .capture_scores import CPF1_SYSTEM, Cell, cas_system_of, load_pairs
from .guides import CONFIGS, repo_root

#: Where the vector file and the feature matrix go, relative to the repository
#: root.
SGDESIGNER_SCORES = "tests/data/reference/scores_sgdesigner.tsv"
SGDESIGNER_FEATURES = "tests/data/reference/features_sgdesigner.npz"

#: Helper run inside ``sgdesigner-crisprhawk``, relative to the repository root.
STACK_HELPER = "tests/reference/sgdesigner_stack.py"

#: Columns the vector file carries, in order.
SGDESIGNER_COLUMNS: Tuple[str, ...] = (
    "sgdesigner",
    "sgdesigner_probability",
    "sgdesigner_svm",
    "sgdesigner_xgboost",
    "sgdesigner_label",
)

#: Context sgDesigner consumes: 20 nt spacer + 3 nt PAM + 3 nt downstream, the
#: slice ``_extract_guide_sequences_sgdesigner`` takes.
CONTEXT_LENGTH = 26

#: Offset of the two fixed PAM bases within that context.
PAM_OFFSET = 21

#: The two bases ``generate_feature`` scans for.
PAM_BASES = "GG"

#: Bases the Perl accepts; it rejects a sequence holding anything else outright.
ALPHABET = frozenset("ACGT")

#: Width of the feature vector ``format_features_25.pm`` emits.
FEATURE_WIDTH = 310

#: Constants of the re-normalisation in ``Stacking_classification.py``.
RENORMALISE_LOW = 30.5
RENORMALISE_HIGH = 76

#: Distribution name to import name, for the packages on sgDesigner's inference
#: path. Needed because the versions are read in an interpreter that cannot be
#: introspected from here, and because not all of them carry metadata.
IMPORT_NAMES: Dict[str, str] = {
    "scikit-learn": "sklearn",
    "xgboost": "xgboost",
    "joblib": "joblib",
    "numpy": "numpy",
    "scipy": "scipy",
}


def published_score(probability: float) -> int:
    """Put a probability through all four of sgDesigner's roundings.

    Three are ``Stacking_classification.py``'s, the fourth is
    ``sgDesigner.pl``'s. Python's ``int`` truncates toward zero, as Perl's does,
    so the last step is written the same way in both languages.

    Parameters
    ----------
    probability : float
        The second-layer logistic regression's output.

    Returns
    -------
    int
        The score production reads.
    """
    scaled = int(probability * 100 + 0.5)
    renormalised = (
        (scaled - RENORMALISE_LOW) / (RENORMALISE_HIGH - RENORMALISE_LOW) * 100
    )
    python_stage = int(renormalised + 0.5)
    return int(python_stage + 0.5)


def is_eligible(context: str) -> bool:
    """Say whether sgDesigner's pipeline will return this context.

    Parameters
    ----------
    context : str
        A guide's 26-mer from ``_extract_guide_sequences_sgdesigner``.

    Returns
    -------
    bool
        True when the Perl emits a window equal to *context*.
    """
    if len(context) != CONTEXT_LENGTH:
        return False
    upper = context.upper()
    if not set(upper) <= ALPHABET:
        return False
    return upper[PAM_OFFSET : PAM_OFFSET + len(PAM_BASES)] == PAM_BASES


def eligible_pairs(pairs: Sequence[Tuple[str, Guide]]) -> Tuple[List[str], List[str]]:
    """Select the guides of one configuration that sgDesigner can score.

    Parameters
    ----------
    pairs : Sequence of (str, Guide)
        One configuration's (row key, guide) pairs.

    Returns
    -------
    tuple
        Row keys and their contexts, aligned, in file order.
    """
    contexts = _extract_guide_sequences_sgdesigner([guide for _, guide in pairs])
    keys: List[str] = []
    kept: List[str] = []
    for (key, _), context in zip(pairs, contexts):
        if is_eligible(context):
            keys.append(key)
            kept.append(context.upper())
    return keys, kept


def sgdesigner_root() -> str:
    """Return the directory ``sgDesigner.pl`` is run from.

    The Perl invokes ``./RNAfold`` by relative path, so this is not merely where
    the script lives: it is the working directory the run requires.

    Returns
    -------
    str
        The ``scores/sgdesigner`` package directory.
    """
    return os.path.abspath(os.path.dirname(str(sgdesigner_module.__file__)))


def models_dir() -> str:
    """Return the directory holding the stack's ``.joblib`` files.

    Returns
    -------
    str
        The ``models`` directory.

    Raises
    ------
    RuntimeError
        If the stack is not the expected twelve artefacts.
    """
    folder = os.path.join(sgdesigner_root(), "models")
    found = sorted(glob.glob(os.path.join(folder, "*.joblib")))
    if len(found) != 12:
        raise RuntimeError(f"expected 12 sgDesigner models, found {len(found)}")
    return folder


def run_pipeline(
    contexts: Sequence[str], outdir: str, conda: str
) -> Tuple[str, str]:
    """Run ``sgDesigner.pl`` over *contexts*, keeping its output.

    Reproduces ``compute_sgdesigner_score``'s invocation - the same two
    environment variables, the same working directory, production's own
    ``_write_guides_fasta`` - with the result and temp directories retained, so
    the feature matrix and the intermediate files can be read.

    Parameters
    ----------
    contexts : Sequence[str]
        The 26-mers to score.
    outdir : str
        Directory to write into; created if absent.
    conda : str
        Conda or mamba executable.

    Returns
    -------
    tuple of str
        The results directory and the temp directory.

    Raises
    ------
    RuntimeError
        If the Perl exits non-zero.
    """
    results = os.path.join(outdir, "sgdesigner_results")
    temp = os.path.join(outdir, "temp")
    for folder in (results, temp):
        os.makedirs(folder, exist_ok=True)
    fasta = os.path.join(outdir, "guides.fa")
    _write_guides_fasta(list(contexts), fasta)
    root = sgdesigner_root()
    command = (
        f"export SGDESIGNER_RESULT_DIR='{results}'; "
        f"export SGDESIGNER_TEMP_DIR='{temp}'; "
        f"perl '{os.path.join(root, 'sgDesigner.pl')}' -f '{fasta}'"
    )
    completed = subprocess.run(
        [
            conda,
            "run",
            "-n",
            vectors.SCORE_ENVIRONMENTS["sgdesigner"],
            "bash",
            "-c",
            command,
        ],
        capture_output=True,
        text=True,
        check=False,
        cwd=root,
    )
    if completed.returncode != 0:
        raise RuntimeError(
            f"sgDesigner.pl exited {completed.returncode}: {completed.stderr[-2000:]}"
        )
    return results, temp


def read_annotation(temp: str) -> List[Tuple[str, str]]:
    """Read which guide and window each feature row belongs to.

    ``gOligo_V2.0_prediction_result.xls`` is written row for row against the
    feature file, so its *n*-th data line annotates the *n*-th feature row. The
    Perl discards nothing between the two, which is what makes the index usable
    as a join key.

    Parameters
    ----------
    temp : str
        The pipeline's temp directory.

    Returns
    -------
    list of (str, str)
        Sequence id and oligo, in feature-row order.
    """
    path = os.path.join(temp, "gOligo_V2.0_prediction_result.xls")
    annotation: List[Tuple[str, str]] = []
    with open(path) as handle:
        handle.readline()  # header
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            annotation.append((fields[1], fields[6].upper()))
    return annotation


def read_features(temp: str) -> np.ndarray:
    """Read the Perl's feature matrix.

    Parameters
    ----------
    temp : str
        The pipeline's temp directory.

    Returns
    -------
    numpy.ndarray
        Rows by :data:`FEATURE_WIDTH`.

    Raises
    ------
    RuntimeError
        If the width is not the expected one.
    """
    path = os.path.join(temp, "custom_features_v2.0.txt")
    rows = []
    with open(path) as handle:
        for line in handle:
            line = line.strip()
            if not line:
                continue
            rows.append([float(field) for field in line.split("\t")])
    matrix: np.ndarray = np.asarray(rows, dtype=np.float64)
    if matrix.ndim != 2 or matrix.shape[1] != FEATURE_WIDTH:
        raise RuntimeError(
            f"{path}: shape {matrix.shape}, expected (n, {FEATURE_WIDTH})"
        )
    return matrix


def read_stack(temp: str, conda: str, repo: str) -> List[Tuple[float, ...]]:
    """Re-run the stacking classifier over the captured features.

    Parameters
    ----------
    temp : str
        The pipeline's temp directory.
    conda : str
        Conda or mamba executable.
    repo : str
        Repository root.

    Returns
    -------
    list of tuple
        ``(label, probability, svm_mean, xgboost_mean)`` per feature row.

    Raises
    ------
    RuntimeError
        If the helper writes a line that is not four floats.
    """
    completed = subprocess.run(
        [
            conda,
            "run",
            "-n",
            vectors.SCORE_ENVIRONMENTS["sgdesigner"],
            "python",
            os.path.join(repo, STACK_HELPER),
            "--features",
            os.path.join(temp, "custom_features_v2.0.txt"),
            "--models",
            models_dir(),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=True,
        cwd=sgdesigner_root(),
        text=True,
    )
    stack: List[Tuple[float, ...]] = []
    for line in completed.stdout.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 4:
            raise RuntimeError(f"sgdesigner_stack wrote {line!r}")
        try:
            stack.append(tuple(float(field) for field in fields))
        except ValueError as error:
            raise RuntimeError(f"sgdesigner_stack wrote {line!r}") from error
    return stack


def feature_names(conda: str, probe: str) -> List[str]:
    """Read the feature names out of the Perl module.

    ``get_seq_features`` returns names alongside values and ``sgDesigner.pl``
    throws them away, so they are asked for directly. Without them the matrix is
    310 anonymous numbers and a port could assemble the columns in a different
    order and still look right.

    Parameters
    ----------
    conda : str
        Conda or mamba executable.
    probe : str
        An eligible context to ask about. A real one from the guide set, not a
        synthetic poly-A string: ``get_seq_features`` folds RNAfold output into
        its features and calls ``exit`` if the fold comes back without a
        structure line.

    Returns
    -------
    list of str
        One name per column.

    Raises
    ------
    RuntimeError
        If the Perl does not return :data:`FEATURE_WIDTH` names.
    """
    script = (
        "use format_features_25;"
        "my ($values, $names) = format_features_25::get_seq_features("
        f'"{probe.lower()}", 0, 3);'
        'print "NAME:$_\\n" for @$names;'
    )
    completed = subprocess.run(
        [
            conda,
            "run",
            "-n",
            vectors.SCORE_ENVIRONMENTS["sgdesigner"],
            "perl",
            "-I.",
            "-e",
            script,
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=True,
        cwd=sgdesigner_root(),
        text=True,
    )
    names = [
        line[len("NAME:") :]
        for line in completed.stdout.splitlines()
        if line.startswith("NAME:")
    ]
    if len(names) != FEATURE_WIDTH:
        raise RuntimeError(
            f"the Perl returned {len(names)} feature names, expected {FEATURE_WIDTH}"
        )
    return names


def capture_config(
    name: str,
    keys: Sequence[str],
    contexts: Sequence[str],
    outdir: str,
    conda: str,
    repo: str,
    verbose: bool,
) -> Tuple[Dict[str, Dict[str, Cell]], Dict[str, np.ndarray]]:
    """Score one configuration's eligible guides.

    Parameters
    ----------
    name : str
        Configuration name, for the progress line.
    keys : Sequence[str]
        Row keys, aligned to *contexts*.
    contexts : Sequence[str]
        The 26-mers to submit.
    outdir : str
        Where the pipeline's output is kept.
    conda : str
        Conda or mamba executable.
    repo : str
        Repository root.
    verbose : bool
        Print a timing line.

    Returns
    -------
    tuple
        Column name to {row key: cell}, and row key to its feature vector.

    Raises
    ------
    RuntimeError
        If the pipeline's files disagree with each other, or a captured
        probability does not round to the captured score.
    """
    started = time()
    results, temp = run_pipeline(contexts, outdir, conda)
    scores = _load_sgdesigner_scores(
        os.path.join(results, "sgDesigner_V2.0_prediction_result.txt"), list(contexts)
    )
    annotation = read_annotation(temp)
    features = read_features(temp)
    stack = read_stack(temp, conda, repo)
    if not len(annotation) == features.shape[0] == len(stack):
        raise RuntimeError(
            f"{name}: {len(annotation)} annotated windows, {features.shape[0]} "
            f"feature rows, {len(stack)} stack rows"
        )

    # The annotation is per window; a guide owns the window whose oligo is the
    # context it submitted, which is the rule _load_sgdesigner_scores applies to
    # the result file.
    owner: Dict[int, int] = {}
    for row, (sequence_id, oligo) in enumerate(annotation):
        index = int(sequence_id.split("_")[1])
        if index < len(contexts) and oligo == contexts[index]:
            owner[index] = row
    missing = [index for index in range(len(contexts)) if index not in owner]
    if missing:
        raise RuntimeError(
            f"{name}: {len(missing)} submitted guides have no window of their "
            f"own; first indices: {missing[:10]}"
        )

    captured: Dict[str, Dict[str, Cell]] = {
        column: {} for column in SGDESIGNER_COLUMNS
    }
    vectors_by_key: Dict[str, np.ndarray] = {}
    for index, key in enumerate(keys):
        row = owner[index]
        label, probability, svm_mean, boost_mean = stack[row]
        # The pipeline's own integer is the authority on what production reads,
        # so the re-run has to land on it through all four roundings.
        if published_score(probability) != int(scores[index]):
            raise RuntimeError(
                f"{name} guide {index}: probability {probability!r} rounds to "
                f"{published_score(probability)}, but the pipeline says "
                f"{int(scores[index])}"
            )
        captured["sgdesigner"][key] = scores[index]
        captured["sgdesigner_probability"][key] = probability
        captured["sgdesigner_svm"][key] = svm_mean
        captured["sgdesigner_xgboost"][key] = boost_mean
        captured["sgdesigner_label"][key] = label
        vectors_by_key[key] = features[row]
    if verbose:
        sys.stdout.write(
            f"   {name}: {len(keys)} eligible guides, "
            f"{len(annotation)} windows scored ({time() - started:.1f}s)\n"
        )
    return captured, vectors_by_key


def check_shared_contexts(
    contexts: Dict[str, List[str]],
    keys: Dict[str, List[str]],
    captured: Dict[str, Dict[str, Cell]],
    features: Dict[str, np.ndarray],
) -> List[str]:
    """Check that a context scores the same wherever it appears.

    Production splits the guides into one chunk per thread and scores each chunk
    in its own process, so a value that moved with batching would be a real
    defect. The three Cas9 configurations submit the same 454 contexts in
    different orders, which tests it for free.

    Parameters
    ----------
    contexts : dict
        Configuration name to its eligible contexts.
    keys : dict
        Configuration name to its row keys, aligned to *contexts*.
    captured : dict
        Column name to {row key: cell}.
    features : dict
        Row key to its feature vector.

    Returns
    -------
    list of str
        One message per disagreement; empty when every shared context agrees.
    """
    by_context: Dict[str, List[str]] = {}
    for name, sequences in contexts.items():
        for key, context in zip(keys[name], sequences):
            by_context.setdefault(context, []).append(key)
    problems: List[str] = []
    for context, members in by_context.items():
        if len(members) < 2:
            continue
        for column in SGDESIGNER_COLUMNS:
            values = {captured[column][key] for key in members}
            if len(values) != 1:
                problems.append(f"{context}: {column} differs: {sorted(values)}")
        first = features[members[0]]
        for key in members[1:]:
            if not np.array_equal(first, features[key]):
                problems.append(f"{context}: feature vectors differ")
                break
    return problems


def probe_production_batching(
    pairs: Dict[str, List[Tuple[str, Guide]]], outdir: str, conda: str
) -> int:
    """Show what production does with a batch holding one ineligible guide.

    Submits the ``xcas9_ngn_20`` configuration exactly as
    ``_sgdesigner_score`` would - every guide, no geometry gate - and reports
    whether ``_load_sgdesigner_scores`` raises.

    Parameters
    ----------
    pairs : dict
        Configuration name to its (row key, guide) pairs.
    outdir : str
        Where the pipeline's output is kept.
    conda : str
        Conda or mamba executable.

    Returns
    -------
    int
        Process exit status: 0 when the defect reproduces.
    """
    name = "xcas9_ngn_20"
    contexts = _extract_guide_sequences_sgdesigner(
        [guide for _, guide in pairs[name]]
    )
    ineligible = sum(1 for context in contexts if not is_eligible(context))
    sys.stdout.write(
        f"submitting all {len(contexts)} {name} guides as production would, "
        f"{ineligible} of them ineligible\n"
    )
    results, _ = run_pipeline([c.upper() for c in contexts], outdir, conda)
    try:
        _load_sgdesigner_scores(
            os.path.join(results, "sgDesigner_V2.0_prediction_result.txt"),
            [c.upper() for c in contexts],
        )
    except RuntimeError as error:
        sys.stdout.write(f"production path raises: {error}\n")
        return 0
    sys.stdout.write("production path returned a score for every guide\n")
    return 1


def sgdesigner_environment(conda: str) -> Dict[str, Union[str, Dict[str, str]]]:
    """Record the environment sgDesigner's inference path ran in.

    Parameters
    ----------
    conda : str
        Conda or mamba executable.

    Returns
    -------
    dict
        ``name``, ``python``, ``packages`` and ``perl``.

    Raises
    ------
    RuntimeError
        If a version cannot be read.
    """
    wanted = vectors.SCORE_PACKAGES["sgdesigner"]
    name = vectors.SCORE_ENVIRONMENTS["sgdesigner"]
    if set(wanted) != set(IMPORT_NAMES):
        raise RuntimeError(
            "IMPORT_NAMES has drifted from SCORE_PACKAGES['sgdesigner']"
        )
    # xgboost 0.80 was installed without distribution metadata, so
    # pkg_resources cannot see it; the module's own __version__ can. Both are
    # tried, in that order, because the distribution version is the better
    # record when it exists.
    code = (
        "import importlib, platform, warnings\n"
        "warnings.filterwarnings('ignore')\n"
        "import pkg_resources\n"
        "print('VER python', platform.python_version())\n"
        f"for package, module in {list(IMPORT_NAMES.items())!r}:\n"
        "    version = None\n"
        "    try:\n"
        "        version = pkg_resources.get_distribution(package).version\n"
        "    except Exception:\n"
        "        try:\n"
        "            version = getattr(importlib.import_module(module),"
        " '__version__', None)\n"
        "        except Exception:\n"
        "            version = None\n"
        "    print('VER', package, version or 'not installed')\n"
    )
    completed = subprocess.run(
        [conda, "run", "-n", name, "python", "-c", code],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=True,
        text=True,
    )
    python = "unknown"
    packages: Dict[str, str] = {}
    for line in completed.stdout.splitlines():
        fields = line.split()
        if len(fields) != 3 or fields[0] != "VER":
            continue
        if fields[1] == "python":
            python = fields[2]
        elif fields[1] in wanted:
            packages[fields[1]] = fields[2]
    missing = [package for package in wanted if package not in packages]
    if python == "unknown" or missing:
        raise RuntimeError(
            f"could not read {name}'s versions; missing {missing or ['python']}"
        )
    return {
        "name": name,
        "python": python,
        "packages": packages,
        "perl": perl_version(conda, name),
    }


def perl_version(conda: str, environment: str) -> str:
    """Read the Perl interpreter's version.

    Half of sgDesigner's inference path is Perl, so its version belongs in the
    provenance as much as scikit-learn's does.

    Parameters
    ----------
    conda : str
        Conda or mamba executable.
    environment : str
        Environment to read it from.

    Returns
    -------
    str
        The version line.

    Raises
    ------
    RuntimeError
        If Perl reports no version.
    """
    completed = subprocess.run(
        [conda, "run", "-n", environment, "perl", "-e", "print $^V"],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=False,
        text=True,
    )
    version = completed.stdout.strip()
    if not version:
        raise RuntimeError(f"perl in {environment} reported no version")
    return version


def main(argv: Optional[List[str]] = None) -> int:
    """Capture the sgDesigner reference vectors.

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
        "--conda", default="mamba", help="conda or mamba executable (default: mamba)"
    )
    parser.add_argument(
        "--workdir",
        help="where the pipeline's output is kept; a temporary directory that "
        "is removed on exit when omitted",
    )
    parser.add_argument(
        "--quiet", action="store_true", help="suppress per-configuration progress"
    )
    parser.add_argument(
        "--skip-model-check",
        action="store_true",
        help="do not verify the models against models.sha256 first (not advised)",
    )
    parser.add_argument(
        "--probe",
        action="store_true",
        help="demonstrate the production batching defect instead of capturing",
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
    contexts: Dict[str, List[str]] = {}
    keys: Dict[str, List[str]] = {}
    captured: Dict[str, Dict[str, Cell]] = {
        column: {} for column in SGDESIGNER_COLUMNS
    }
    features: Dict[str, np.ndarray] = {}

    with tempfile.TemporaryDirectory(prefix="sgdesigner_capture_") as scratch:
        workdir = args.workdir or scratch
        if args.probe:
            return probe_production_batching(
                pairs, os.path.join(workdir, "probe"), args.conda
            )
        started = time()
        for config in CONFIGS:
            if cas_system_of(config) == CPF1_SYSTEM:
                continue
            keys[config.name], contexts[config.name] = eligible_pairs(
                pairs[config.name]
            )
            if not keys[config.name]:
                if verbose:
                    sys.stdout.write(f"   {config.name}: no eligible guides, skipped\n")
                continue
            cells, vectors_by_key = capture_config(
                config.name,
                keys[config.name],
                contexts[config.name],
                os.path.join(workdir, config.name),
                args.conda,
                repo,
                verbose,
            )
            for column, values in cells.items():
                captured[column].update(values)
            features.update(vectors_by_key)
        names = feature_names(args.conda, contexts[CONFIGS[0].name][0])
        if verbose:
            sys.stdout.write(f"   all configurations in {time() - started:.1f}s\n")

    problems = check_shared_contexts(contexts, keys, captured, features)
    if problems:
        sys.stderr.write(
            f"{len(problems)} shared contexts disagree between configurations:\n"
        )
        for problem in problems[:10]:
            sys.stderr.write(f"  {problem}\n")
        return 1

    ordered = [key for config in CONFIGS for key in keys.get(config.name, [])]
    rows: List[Dict[str, Union[float, str]]] = [
        {
            vectors.KEY_COLUMN: key,
            **{column: captured[column][key] for column in SGDESIGNER_COLUMNS},
        }
        for key in ordered
    ]
    environment = sgdesigner_environment(args.conda)
    # environment, python, platform and packages describe the orchestrating
    # interpreter in crisprhawk-dev, where none of this ran; the environment that
    # did is recorded beside them.
    provenance = vectors.build_provenance(
        list(SGDESIGNER_COLUMNS),
        len(rows),
        repo,
        extra={
            "sgdesigner_environment": environment,
            "rnafold": "bundled x86-64 ELF, scores/sgdesigner/RNAfold",
        },
    )
    vectors.write_scores(
        os.path.join(repo, SGDESIGNER_SCORES),
        list(SGDESIGNER_COLUMNS),
        rows,
        provenance,
        notes=[
            "The Cas9 guides sgDesigner can score: 26 nt context, no N, GG at "
            "offsets 21-22. Production applies no such gate and aborts the whole "
            "search on an ineligible guide; see the module docstring.",
            "sgdesigner is the integer production reads, after four roundings. "
            "sgdesigner_probability is the second-layer probability before any "
            "of them; sgdesigner_svm and sgdesigner_xgboost are the two means "
            "that layer was given.",
            "The provenance's environment, python, platform and packages are "
            "the orchestrating interpreter in crisprhawk-dev. Every column here "
            "was computed in sgdesigner-crisprhawk; its interpreter, packages "
            "and Perl are under extra.sgdesigner_environment.",
        ],
    )
    sys.stdout.write(
        f"{len(rows)} rows x {len(SGDESIGNER_COLUMNS)} columns -> {SGDESIGNER_SCORES}\n"
    )

    matrix = np.asarray([features[key] for key in ordered], dtype=np.float64)
    feature_provenance = vectors.build_provenance(
        list(SGDESIGNER_COLUMNS),
        matrix.shape[0],
        repo,
        extra={
            "sgdesigner_environment": environment,
            "matrix": "format_features_25.pm::get_seq_features, 310 columns",
            "rows": "aligned to scores_sgdesigner.tsv, same order",
        },
    )
    vectors.write_features(
        os.path.join(repo, SGDESIGNER_FEATURES), matrix, names, feature_provenance
    )
    sys.stdout.write(
        f"{matrix.shape[0]} x {matrix.shape[1]} -> {SGDESIGNER_FEATURES}\n"
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
