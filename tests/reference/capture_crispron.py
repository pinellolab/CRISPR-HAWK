"""Capture the reference vectors for CRISPRon.

Issue #13, action 13.7. Run once, by hand, in ``crisprhawk-dev``::

    conda run -n crisprhawk-dev python -m tests.reference.capture_crispron

Separate from action 13.5 because CRISPRon is not computed in process: it is a
shell pipeline into ``crispron-crisprhawk`` - ``CRISPRon.sh`` ->
``get_30mers_from_fa.py`` -> ``CRISPRspec_CRISPRoff_pipeline.py --no_azimuth``
-> ``DeepCRISPRon_eval.py`` over six SavedModels - it needs ``RNAfold`` on
``PATH``, and a failure in it should not hold up the six scores that do run in
process. CRISPRon is only ported in v0.4.0, but its environment is captured now,
while it still exists.

What a row holds
----------------
``crispron``
    The score production receives, read from ``crispron.csv``. Two decimals: see
    below.
``crispron_raw``
    The same prediction before that rounding, re-run by
    :mod:`tests.reference.crispron_predict`.
``RNA_DNA_eng``, ``RNA_DNA_eng_weighted``, ``DNA_DNA_opening``,
``spacer_self_fold``, ``CRISPRoff_score``
    The five energy features ``CRISPRspec_CRISPRoff_pipeline.py:449-453``
    computes, read from ``CRISPRparams.tsv`` at full precision. They are what a
    ViennaRNA-based port has to reproduce, and the only part of CRISPRon that
    will not become pure NumPy. ``CRISPRoff_score`` is also the network's scalar
    input, so it is both a feature and an intermediate.

Why two score columns
---------------------
``DeepCRISPRon_eval.py:132`` writes its result with ``'%.2f' % sv``. CRISPR-HAWK
parses that text, so the number production stores has two decimals and the other
fourteen digits are gone before ``compute_crispron_score`` returns. Committing
only that would give the v0.4.0 port a target it could miss by 0.005 and still
pass, so the ensemble is re-run at full precision alongside it. Both are real
measurements of different things: ``crispron`` is the contract
``compute_crispron_score`` must keep, ``crispron_raw`` is the contract the
network must keep. The capture asserts ``'%.2f'`` of the second reproduces the
first for every row, which is also what makes the re-run trustworthy - a drifted
copy of the preprocessing would not agree to the printed digit on 1,362 rows.

Which guides are here
---------------------
The guides CRISPRon can score, which is not the same as the guides production
hands it. ``get_30mers_from_fa.py`` slides a 30-nt window over both strands of
each submitted sequence and emits only windows carrying ``GG`` at offsets 25-26
(``PAMoffset``), skipping any window with a base outside ``ACGTU``;
``_load_crispron_scores`` then keeps the window whose sequence is the submitted
30-mer verbatim. A guide therefore scores only if its context is exactly 30 nt,
holds no ``N``, and has ``GG`` in the last two PAM positions. Of the guide set's
3,243 Cas9 guides, 1,362 qualify - every guide of ``cas9_ngg_20``, and the
``NGG`` subset of ``xcas9_ngn_20`` and ``cas9_nrg_20``.

Splitting on applicability is the same choice action 13.5 made for Elevation-on
and DeepCpf1: a file where every cell is a real measurement, rather than one
padded with sentinels that cannot be told apart from a genuine refusal.

.. warning::

   Production does not apply that rule. ``_scoring_guides_cas9``
   (``scoring.py:782``) calls ``_crispron_score`` for **every** Cas9 and xCas9
   guide with no geometry gate, and ``_load_crispron_scores`` raises
   ``RuntimeError`` when any submitted guide comes back unscored. One ineligible
   guide therefore aborts the whole search, not just its own row - so
   ``crisprhawk search`` with ``-p NRG``, ``-p NGN``, ``-g 21``, or any guide
   spanning an ``N`` fails outright whenever the CRISPRon environment is
   configured. Measured, not inferred: see ``--probe``. That is a production
   defect, filed separately; it is not something this capture should paper over,
   and it is why the rows here are chosen by eligibility instead of by batching
   each configuration whole as action 13.5 does.

Grouping is per configuration
-----------------------------
Each configuration's eligible guides are submitted as one batch, so the pipeline
sees the list production would have handed it minus the guides that would have
killed the run. CRISPRon scores a guide from its own sequence alone, so grouping
cannot change a value - and the capture proves it, by checking that the 454
spacers shared by the three configurations get identical cells in all three.
"""

import argparse
import csv
import glob
import os
import subprocess
import sys
import tempfile
from time import time
from typing import Dict, List, Optional, Sequence, Tuple, Union

from crisprhawk.guide import Guide
from crisprhawk.scores.crispron import crispron as crispron_module
from crisprhawk.scores.crispron.crispron import (
    _load_crispron_scores,
    _write_guides_fasta,
)
from crisprhawk.scoring import _extract_guide_sequences

from . import fingerprint_models, vectors
from .capture_scores import CPF1_SYSTEM, Cell, cas_system_of, load_pairs
from .guides import CONFIGS, repo_root

#: Where the vector file goes, relative to the repository root.
CRISPRON_SCORES = "tests/data/reference/scores_crispron.tsv"

#: Helper run inside ``crispron-crisprhawk``, relative to the repository root.
PREDICT_HELPER = "tests/reference/crispron_predict.py"

#: Columns the file carries, in order. The two scores first, then the energy
#: features in the order ``CRISPRparams.tsv`` writes them.
ENERGY_FEATURES: Tuple[str, ...] = (
    "RNA_DNA_eng",
    "RNA_DNA_eng_weighted",
    "DNA_DNA_opening",
    "spacer_self_fold",
    "CRISPRoff_score",
)
CRISPRON_COLUMNS: Tuple[str, ...] = ("crispron", "crispron_raw", *ENERGY_FEATURES)

#: Context CRISPRon consumes: 4 nt upstream + 20 nt spacer + 3 nt PAM + 3 nt
#: downstream, the slice ``_extract_guide_sequences`` takes.
CONTEXT_LENGTH = 30

#: Offset of the two fixed PAM bases within that context, ``PRE_GUIDE + GUIDE +
#: PRE_PAM`` from ``get_30mers_from_fa.py``.
PAM_OFFSET = 25

#: The two bases ``get_30mers_from_fa.py`` requires at :data:`PAM_OFFSET`.
PAM_BASES = "GG"

#: Bases the pipeline accepts; anything else resets its window.
ALPHABET = frozenset("ACGTU")

#: Slice of the context that becomes the 23-mer in ``CRISPRparams.tsv``.
GUIDE_PAM_SLICE = slice(4, PAM_OFFSET + len(PAM_BASES))


def is_eligible(context: str) -> bool:
    """Say whether CRISPRon's pipeline will return this context.

    Parameters
    ----------
    context : str
        A guide's 30-mer from ``_extract_guide_sequences``.

    Returns
    -------
    bool
        True when the pipeline emits a window equal to *context*.
    """
    if len(context) != CONTEXT_LENGTH:
        return False
    upper = context.upper()
    if not set(upper) <= ALPHABET:
        return False
    return upper[PAM_OFFSET : PAM_OFFSET + len(PAM_BASES)] == PAM_BASES


def eligible_pairs(
    pairs: Sequence[Tuple[str, Guide]]
) -> Tuple[List[str], List[str]]:
    """Select the guides of one configuration that CRISPRon can score.

    Parameters
    ----------
    pairs : Sequence of (str, Guide)
        One configuration's (row key, guide) pairs.

    Returns
    -------
    tuple
        Row keys and their contexts, aligned, in file order.
    """
    contexts = _extract_guide_sequences([guide for _, guide in pairs])
    keys: List[str] = []
    kept: List[str] = []
    for (key, _), context in zip(pairs, contexts):
        if is_eligible(context):
            keys.append(key)
            kept.append(context.upper())
    return keys, kept


def crispron_root() -> str:
    """Return the directory ``CRISPRon.sh`` is run from.

    Returns
    -------
    str
        The ``scores/crispron`` package directory.
    """
    return os.path.abspath(os.path.dirname(str(crispron_module.__file__)))


def model_dirs() -> List[str]:
    """Return the ensemble's SavedModel directories in pipeline order.

    ``CRISPRon.sh`` passes ``$DATADIR/deep_models/best/*/`` to
    ``DeepCRISPRon_eval.py``, which the shell expands in sorted order. Since the
    ensemble average accumulates in that order and ``float32`` addition is not
    associative, the order is part of the result.

    Returns
    -------
    list of str
        Directories, sorted.

    Raises
    ------
    RuntimeError
        If the ensemble is not the expected six models.
    """
    pattern = os.path.join(crispron_root(), "data", "deep_models", "best", "*", "")
    found = sorted(glob.glob(pattern))
    if len(found) != 6:
        raise RuntimeError(
            f"expected 6 CRISPRon SavedModel directories, found {len(found)}"
        )
    return found


def run_pipeline(contexts: Sequence[str], outdir: str, conda: str) -> str:
    """Run ``CRISPRon.sh`` over *contexts* into a directory that is kept.

    ``compute_crispron_score`` runs the same pipeline inside a
    ``TemporaryDirectory``, which discards ``CRISPRparams.tsv`` before anything
    can read it. This reproduces the call with the output retained, writing the
    guide FASTA with production's own ``_write_guides_fasta`` so the ids and
    casing match what production submits.

    Parameters
    ----------
    contexts : Sequence[str]
        The 30-mers to score.
    outdir : str
        Directory to write into; created if absent.
    conda : str
        Conda or mamba executable.

    Returns
    -------
    str
        The results directory the pipeline wrote.
    """
    os.makedirs(outdir, exist_ok=True)
    fasta = os.path.join(outdir, "guides.fa")
    results = os.path.join(outdir, "crispron_results")
    _write_guides_fasta(list(contexts), fasta)
    root = crispron_root()
    subprocess.run(
        [
            conda,
            "run",
            "-n",
            vectors.SCORE_ENVIRONMENTS["crispron"],
            "bash",
            os.path.join(root, "bin", "CRISPRon.sh"),
            fasta,
            results,
        ],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
        check=True,
        cwd=root,
    )
    return results


def read_window_ids(results: str, contexts: Sequence[str]) -> Dict[int, str]:
    """Map each submitted guide to the pipeline's id for its window.

    The pipeline names a window ``guide_<i>_<strand>_<offset>`` and emits more
    than one per submission: a reverse-strand window inside a submitted 30-mer
    can carry ``GG`` at the PAM offset too. Only the window whose sequence is the
    submitted 30-mer verbatim belongs to guide *i*, which is the rule
    ``_load_crispron_scores`` applies.

    Parameters
    ----------
    results : str
        The pipeline's results directory.
    contexts : Sequence[str]
        The 30-mers submitted, in order.

    Returns
    -------
    dict
        Guide index to window id.

    Raises
    ------
    RuntimeError
        If a submitted guide has no window of its own.
    """
    found: Dict[int, str] = {}
    with open(os.path.join(results, "crispron.csv"), newline="") as handle:
        for row in csv.DictReader(handle):
            index = int(row["ID"].split("_")[1])
            if index < len(contexts) and row["30mer"].upper() == contexts[index]:
                found[index] = row["ID"]
    missing = [index for index in range(len(contexts)) if index not in found]
    if missing:
        raise RuntimeError(
            f"{len(missing)} submitted guides have no window of their own; "
            f"first indices: {missing[:10]}"
        )
    return found


def read_energy_features(results: str) -> Dict[str, Dict[str, float]]:
    """Read ``CRISPRparams.tsv``.

    Parameters
    ----------
    results : str
        The pipeline's results directory.

    Returns
    -------
    dict
        Window id to its five features, plus ``guideSeq`` under that key.

    Raises
    ------
    RuntimeError
        If the file's columns are not the five expected features.
    """
    path = os.path.join(results, "CRISPRparams.tsv")
    features: Dict[str, Dict[str, float]] = {}
    sequences: Dict[str, str] = {}
    with open(path) as handle:
        header = handle.readline().rstrip("\n").split("\t")
        if tuple(header[2:]) != ENERGY_FEATURES:
            raise RuntimeError(
                f"{path}: columns are {header[2:]}, expected {list(ENERGY_FEATURES)}"
            )
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            features[fields[0]] = {
                name: float(value)
                for name, value in zip(ENERGY_FEATURES, fields[2:])
            }
            sequences[fields[0]] = fields[1]
    for window, sequence in sequences.items():
        features[window]["_guide_pam"] = sequence  # type: ignore[assignment]
    return features


def read_rounded_scores(results: str, contexts: Sequence[str]) -> List[float]:
    """Read the scores production would receive.

    Uses production's own ``_load_crispron_scores``, so the capture inherits its
    matching rule rather than restating it.

    Parameters
    ----------
    results : str
        The pipeline's results directory.
    contexts : Sequence[str]
        The 30-mers submitted, in order.

    Returns
    -------
    list of float
        One score per submitted guide.
    """
    scores: List[float] = _load_crispron_scores(
        os.path.join(results, "crispron.csv"), list(contexts)
    )
    return scores


def read_raw_scores(results: str, conda: str, repo: str) -> Dict[str, float]:
    """Re-run the ensemble at full precision.

    Parameters
    ----------
    results : str
        The pipeline's results directory.
    conda : str
        Conda or mamba executable.
    repo : str
        Repository root.

    Returns
    -------
    dict
        Window id to the averaged prediction, before ``'%.2f'``.

    Raises
    ------
    RuntimeError
        If the helper writes a line that is not ``id<TAB>float``.
    """
    completed = subprocess.run(
        [
            conda,
            "run",
            "-n",
            vectors.SCORE_ENVIRONMENTS["crispron"],
            "python",
            os.path.join(repo, PREDICT_HELPER),
            "--thirty-mers",
            os.path.join(results, "30mers.fa"),
            "--params",
            os.path.join(results, "CRISPRparams.tsv"),
            "--models",
            *model_dirs(),
        ],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=True,
        cwd=crispron_root(),
        text=True,
    )
    raw: Dict[str, float] = {}
    for line in completed.stdout.splitlines():
        if not line.strip():
            continue
        fields = line.split("\t")
        if len(fields) != 2:
            raise RuntimeError(f"crispron_predict wrote {line!r}")
        try:
            raw[fields[0]] = float(fields[1])
        except ValueError as error:
            raise RuntimeError(f"crispron_predict wrote {line!r}") from error
    return raw


def capture_config(
    name: str,
    keys: Sequence[str],
    contexts: Sequence[str],
    outdir: str,
    conda: str,
    repo: str,
    verbose: bool,
) -> Dict[str, Dict[str, Cell]]:
    """Score one configuration's eligible guides.

    Parameters
    ----------
    name : str
        Configuration name, for the progress line.
    keys : Sequence[str]
        Row keys, aligned to *contexts*.
    contexts : Sequence[str]
        The 30-mers to submit.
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
    dict
        Column name to {row key: cell}.

    Raises
    ------
    RuntimeError
        If a raw prediction does not round to the score production reads, or a
        window has no energy features.
    """
    started = time()
    results = run_pipeline(contexts, outdir, conda)
    windows = read_window_ids(results, contexts)
    rounded = read_rounded_scores(results, contexts)
    raw = read_raw_scores(results, conda, repo)
    features = read_energy_features(results)

    captured: Dict[str, Dict[str, Cell]] = {
        column: {} for column in CRISPRON_COLUMNS
    }
    for index, key in enumerate(keys):
        window = windows[index]
        if window not in features:
            raise RuntimeError(f"{window} has no row in CRISPRparams.tsv")
        if window not in raw:
            raise RuntimeError(f"{window} has no re-run prediction")
        # The pipeline's own text is the authority on what production reads, so
        # the re-run has to reproduce it to the printed digit.
        if f"{raw[window]:.2f}" != f"{rounded[index]:.2f}":
            raise RuntimeError(
                f"{window}: re-run gives {raw[window]!r}, which prints as "
                f"{raw[window]:.2f}, but crispron.csv says {rounded[index]:.2f}"
            )
        expected_23mer = contexts[index][GUIDE_PAM_SLICE]
        if features[window]["_guide_pam"] != expected_23mer:
            raise RuntimeError(
                f"{window}: CRISPRparams.tsv holds "
                f"{features[window]['_guide_pam']!r}, expected {expected_23mer!r}"
            )
        captured["crispron"][key] = rounded[index]
        captured["crispron_raw"][key] = raw[window]
        for column in ENERGY_FEATURES:
            captured[column][key] = features[window][column]
    if verbose:
        sys.stdout.write(
            f"   {name}: {len(keys)} eligible guides ({time() - started:.1f}s)\n"
        )
    return captured


def check_shared_spacers(
    contexts: Dict[str, List[str]],
    keys: Dict[str, List[str]],
    captured: Dict[str, Dict[str, Cell]],
) -> List[str]:
    """Check that a context scores the same in every configuration it appears in.

    CRISPRon reads one guide at a time, so batching cannot move a value. The
    three Cas9 configurations share their whole eligible set - ``NGG`` is a
    subset of both ``NGN`` and ``NRG`` - which makes this free to check and
    makes a silent batching dependence impossible to miss.

    Parameters
    ----------
    contexts : dict
        Configuration name to its eligible contexts.
    keys : dict
        Configuration name to its row keys, aligned to *contexts*.
    captured : dict
        Column name to {row key: cell}.

    Returns
    -------
    list of str
        One message per disagreement; empty when every shared context agrees.
    """
    by_context: Dict[str, List[Tuple[str, str]]] = {}
    for name, sequences in contexts.items():
        for key, context in zip(keys[name], sequences):
            by_context.setdefault(context, []).append((name, key))
    problems: List[str] = []
    for context, members in by_context.items():
        if len(members) < 2:
            continue
        for column in CRISPRON_COLUMNS:
            values = {captured[column][key] for _, key in members}
            if len(values) != 1:
                problems.append(
                    f"{context}: {column} differs between "
                    f"{[name for name, _ in members]}: {sorted(values)}"
                )
    return problems


def probe_production_batching(
    pairs: Dict[str, List[Tuple[str, Guide]]], outdir: str, conda: str
) -> int:
    """Show what production does with a batch holding one ineligible guide.

    Submits the ``xcas9_ngn_20`` configuration exactly as
    ``_scoring_guides_cas9`` would - every guide, no geometry gate - and reports
    whether ``_load_crispron_scores`` raises. Run with ``--probe``; it is a
    demonstration of the defect in this module's warning, not part of the
    capture.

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
    contexts = _extract_guide_sequences([guide for _, guide in pairs[name]])
    ineligible = sum(1 for context in contexts if not is_eligible(context))
    sys.stdout.write(
        f"submitting all {len(contexts)} {name} guides as production would, "
        f"{ineligible} of them ineligible\n"
    )
    results = run_pipeline(contexts, outdir, conda)
    try:
        read_rounded_scores(results, contexts)
    except RuntimeError as error:
        sys.stdout.write(f"production path raises: {error}\n")
        return 0
    sys.stdout.write("production path returned a score for every guide\n")
    return 1


def main(argv: Optional[List[str]] = None) -> int:
    """Capture the CRISPRon reference vectors.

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
    with tempfile.TemporaryDirectory(prefix="crispron_capture_") as scratch:
        workdir = args.workdir or scratch
        if args.probe:
            return probe_production_batching(
                pairs, os.path.join(workdir, "probe"), args.conda
            )

        contexts: Dict[str, List[str]] = {}
        keys: Dict[str, List[str]] = {}
        captured: Dict[str, Dict[str, Cell]] = {
            column: {} for column in CRISPRON_COLUMNS
        }
        started = time()
        for config in CONFIGS:
            if cas_system_of(config) == CPF1_SYSTEM:
                continue
            keys[config.name], contexts[config.name] = eligible_pairs(
                pairs[config.name]
            )
            if not keys[config.name]:
                if verbose:
                    sys.stdout.write(
                        f"   {config.name}: no eligible guides, skipped\n"
                    )
                continue
            for column, cells in capture_config(
                config.name,
                keys[config.name],
                contexts[config.name],
                os.path.join(workdir, config.name),
                args.conda,
                repo,
                verbose,
            ).items():
                captured[column].update(cells)
        if verbose:
            sys.stdout.write(
                f"   all configurations in {time() - started:.1f}s\n"
            )

    problems = check_shared_spacers(contexts, keys, captured)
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
            **{column: captured[column][key] for column in CRISPRON_COLUMNS},
        }
        for key in ordered
    ]
    # environment, python, platform and packages describe the interpreter that
    # orchestrates the capture, which is crisprhawk-dev. Nothing on CRISPRon's
    # inference path lives there, so the environment that does is recorded in
    # full beside them rather than folded into them.
    provenance = vectors.build_provenance(
        list(CRISPRON_COLUMNS),
        len(rows),
        repo,
        extra={
            "crispron_environment": crispron_environment(args.conda),
            "models": [os.path.relpath(path, repo) for path in model_dirs()],
        },
    )
    path = os.path.join(repo, CRISPRON_SCORES)
    vectors.write_scores(
        path,
        list(CRISPRON_COLUMNS),
        rows,
        provenance,
        notes=[
            "The Cas9 guides CRISPRon can score: 30 nt context, no N, GG at "
            "offsets 25-26. Production applies no such gate and aborts the "
            "whole search on an ineligible guide; see the module docstring.",
            "crispron is what production reads, rounded to 2 dp by "
            "DeepCRISPRon_eval.py:132. crispron_raw is the same prediction "
            "before that rounding, re-run over the same six SavedModels, one "
            "sequence per batch so no cell depends on its neighbours.",
            "The provenance's environment, python, platform and packages are "
            "the orchestrating interpreter in crisprhawk-dev. Every column here "
            "was computed in crispron-crisprhawk; its interpreter, packages and "
            "RNAfold are under extra.crispron_environment.",
        ],
    )
    sys.stdout.write(
        f"{len(rows)} rows x {len(CRISPRON_COLUMNS)} columns -> {CRISPRON_SCORES}\n"
    )
    return 0


def crispron_environment(conda: str) -> Dict[str, Union[str, Dict[str, str]]]:
    """Record the environment CRISPRon's inference path actually ran in.

    ``vectors.package_versions`` resolves versions in the capturing interpreter,
    where TensorFlow is not installed and NumPy is the wrong NumPy, so the
    environment that holds the inference path reports its own: its interpreter
    version, the packages on that path, and ``RNAfold``, which produces the
    energy features and is not a Python package at all.

    Parameters
    ----------
    conda : str
        Conda or mamba executable.

    Returns
    -------
    dict
        ``name``, ``python``, ``packages`` and ``rnafold``.
    """
    wanted = vectors.SCORE_PACKAGES["crispron"]
    name = vectors.SCORE_ENVIRONMENTS["crispron"]
    code = (
        "import importlib.metadata as meta, platform\n"
        "print('python', platform.python_version())\n"
        f"for package in {list(wanted)!r}:\n"
        "    try:\n"
        "        print(package, meta.version(package))\n"
        "    except meta.PackageNotFoundError:\n"
        "        print(package, 'not installed')\n"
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
        if len(fields) != 2:
            continue
        if fields[0] == "python":
            python = fields[1]
        elif fields[0] in wanted:
            packages[fields[0]] = fields[1]
    missing = [package for package in wanted if package not in packages]
    if python == "unknown" or missing:
        raise RuntimeError(
            f"could not read {name}'s versions; missing {missing or ['python']}"
        )
    return {
        "name": name,
        "python": python,
        "packages": packages,
        "rnafold": rnafold_version(conda, name),
    }


def rnafold_version(conda: str, environment: str) -> str:
    """Read ``RNAfold --version`` from the CRISPRon environment.

    The energy features come out of ViennaRNA, not out of Python, so its version
    belongs in the provenance beside the packages.

    Parameters
    ----------
    conda : str
        Conda or mamba executable.
    environment : str
        Environment to read it from.

    Returns
    -------
    str
        The version string.

    Raises
    ------
    RuntimeError
        If RNAfold does not report a version, since the features cannot be
        attributed without it.
    """
    completed = subprocess.run(
        [conda, "run", "-n", environment, "RNAfold", "--version"],
        stdout=subprocess.PIPE,
        stderr=subprocess.DEVNULL,
        check=False,
        text=True,
    )
    for line in completed.stdout.splitlines():
        if line.startswith("RNAfold"):
            return line.strip()
    raise RuntimeError(f"RNAfold in {environment} reported no version")


if __name__ == "__main__":
    sys.exit(main())
