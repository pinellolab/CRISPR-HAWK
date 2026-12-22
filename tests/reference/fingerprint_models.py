"""Fingerprint every model file CRISPR-HAWK's scorers read at inference time.

Issue #13, action 13.2. The reference score vectors are only meaningful next to
a record of what produced them, and the models are half of that record: a vector
captured against one ``RuleSet3.pkl`` says nothing about a port checked against
another. Every capture in this milestone refuses to run unless the models on
disk match this manifest.

What the manifest covers, and what it does not
----------------------------------------------
**Model artefacts only** - the data a scorer loads. Source code is excluded, not
because it matters less but because git already pins it: a changed
``sgDesigner.pl`` shows up in a diff, a changed ``SVM_model0.joblib`` does not.
The one binary exception is ``sgdesigner/RNAfold``, a committed x86-64 ELF whose
behaviour cannot be read off a diff at all.

The inventory is written out by hand rather than globbed. A glob would silently
absorb a new file and call the result unchanged, and it could not record which
files are actually read: of Elevation's seven pickles only five are on the
on-target path, and of Azimuth's two saved models only one.

Paths
-----
Repository files are recorded relative to the repository root. ``rs3`` ships its
model inside its own package, so those are recorded relative to the environment
prefix under a ``${CONDA_PREFIX}`` token - which keeps an absolute home path out
of a committed file, and makes it obvious that those entries belong to an
environment rather than to the checkout.

Usage
-----
Run inside ``crisprhawk-dev``, which is where every capture runs and the only
environment where ``rs3`` can be located::

    conda run -n crisprhawk-dev python tests/reference/fingerprint_models.py
    conda run -n crisprhawk-dev python tests/reference/fingerprint_models.py --check

``--check`` re-hashes everything and exits non-zero on the first disagreement.
The manifest is also readable by ``sha256sum -c --ignore-missing``, which
verifies the repository entries and skips the ``${CONDA_PREFIX}`` ones.
"""

import argparse
import hashlib
import importlib.util
import os
import platform
import subprocess
import sys
import textwrap
from datetime import datetime, timezone
from typing import List, NamedTuple, Optional, Tuple

#: Repository-relative root of the bundled score packages.
SCORES_ROOT = "src/crisprhawk/scores"

#: Stands in for the environment prefix in a manifest path, so no absolute home
#: path is ever committed.
ENV_TOKEN = "${CONDA_PREFIX}"

#: Where the manifest lives, relative to the repository root.
DEFAULT_MANIFEST = "tests/data/reference/models.sha256"

#: Width the per-artefact notes are wrapped to, so the manifest stays readable
#: in a terminal. It is a comment in a data file, not code, so it does not have
#: to match black's 88.
_NOTE_WIDTH = 78

#: Bytes read per hash update. The largest artefact is 80 MB (``100.pt``), so a
#: fixed buffer keeps memory flat regardless of the inventory.
_CHUNK_SIZE = 1 << 20

#: The six CRISPRon SavedModel directories, and the three files TensorFlow writes
#: into each. Expanded into 18 entries below.
_CRISPRON_MODELS = ("1", "2", "3", "4", "5", "6")
_SAVEDMODEL_FILES = (
    "saved_model.pb",
    "variables/variables.index",
    "variables/variables.data-00000-of-00001",
)


class Artefact(NamedTuple):
    """One model file, and what is known about it.

    Attributes
    ----------
    score : str
        The score whose loader opens the file.
    relpath : str
        Path relative to ``root``: the repository root, or the environment
        prefix.
    root : str
        Either ``"repo"`` or ``"env"``.
    read : bool
        Whether the file is opened on the on-target inference path as
        ``scoring.py`` drives it. A file that is present but unread is still
        fingerprinted, so that a port knows what it does *not* have to replace.
    note : str
        Why the file is, or is not, on that path.
    """

    score: str
    relpath: str
    root: str
    read: bool
    note: str


def _crispron_artefacts() -> List[Artefact]:
    """Expand the six CRISPRon SavedModels into one artefact per file.

    Returns
    -------
    list of Artefact
        Eighteen entries, in model then file order.
    """
    return [
        Artefact(
            "crispron",
            f"{SCORES_ROOT}/crispron/data/deep_models/best/{model}.model.best/{name}",
            "repo",
            True,
            f"ensemble member {model} of 6, evaluated by DeepCRISPRon_eval.py",
        )
        for model in _CRISPRON_MODELS
        for name in _SAVEDMODEL_FILES
    ]


def _sgdesigner_artefacts() -> List[Artefact]:
    """Expand sgDesigner's stacked ensemble into one artefact per file.

    Returns
    -------
    list of Artefact
        The five SVMs, five boosters, the stacker, the feature range, and the
        bundled RNAfold binary.
    """
    artefacts = [
        Artefact(
            "sgdesigner",
            f"{SCORES_ROOT}/sgdesigner/models/train_range.joblib",
            "repo",
            True,
            "feature min/max used to scale the 25 features before the SVMs",
        )
    ]
    artefacts += [
        Artefact(
            "sgdesigner",
            f"{SCORES_ROOT}/sgdesigner/models/SVM_model{i}.joblib",
            "repo",
            True,
            f"first-layer SVM {i} of 5; pickled against scikit-learn < 0.22 and "
            "no longer loadable outside sgdesigner-crisprhawk",
        )
        for i in range(5)
    ]
    artefacts += [
        Artefact(
            "sgdesigner",
            f"{SCORES_ROOT}/sgdesigner/models/XGBoost_model{i}.joblib",
            "repo",
            True,
            f"first-layer booster {i} of 5, xgboost 0.80",
        )
        for i in range(5)
    ]
    artefacts.append(
        Artefact(
            "sgdesigner",
            f"{SCORES_ROOT}/sgdesigner/models/second_logistic_model.joblib",
            "repo",
            True,
            "second-layer logistic stacker over the ten first-layer outputs",
        )
    )
    artefacts.append(
        Artefact(
            "sgdesigner",
            f"{SCORES_ROOT}/sgdesigner/RNAfold",
            "repo",
            True,
            "committed x86-64 ELF, invoked as ./RNAfold by format_features_25.pm; "
            "the reason sgDesigner cannot run on Apple Silicon",
        )
    )
    return artefacts


#: Every model file the eight scorers read, written out by hand. The order is
#: the order the manifest is grouped in.
INVENTORY: Tuple[Artefact, ...] = (
    Artefact(
        "azimuth",
        f"{SCORES_ROOT}/azimuth/saved_models/V3_model_nopos.pickle",
        "repo",
        True,
        "sklearn GradientBoostingRegressor, 627 features, 100 estimators; "
        "predict() selects it whenever aa_cut and percent_peptide are None, "
        "which is how scoring.py always calls it",
    ),
    Artefact(
        "azimuth",
        f"{SCORES_ROOT}/azimuth/saved_models/V3_model_full.pickle",
        "repo",
        False,
        "the gene-position variant; unreachable without aa_cut/percent_peptide",
    ),
    Artefact(
        "rs3",
        "rs3/RuleSet3.pkl",
        "env",
        True,
        "lightgbm LGBMRegressor, 2279 trees, 632 features; ships inside the rs3 "
        "package, so it is in neither the repository nor the Zenodo catalogue",
    ),
    Artefact(
        "rs3",
        "rs3/target_model.pkl",
        "env",
        False,
        "target-site model, unused by predict_seq",
    ),
    Artefact(
        "rs3",
        "rs3/target_lite_model.pkl",
        "env",
        False,
        "lite target-site model, unused by predict_seq",
    ),
    Artefact(
        "cfdon",
        f"{SCORES_ROOT}/cfdscore/models/mismatch_score.pkl",
        "repo",
        True,
        "RNA:DNA mismatch penalties, 20 positions x 12 pairs = 240 keys; "
        "CRISPRme2's copy is the same 240 plus 152 bulge keys, so the two "
        "differ by what CRISPRme2 added, not by their shared values (#18)",
    ),
    Artefact(
        "cfdon",
        f"{SCORES_ROOT}/cfdscore/models/pam_scores.pkl",
        "repo",
        True,
        "16 two-base PAM penalties, keyed by pam[-2:]; byte-identical to the "
        "table CRISPRme2 ships (sha256 ae486444... in its cfd_provenance.json), "
        "so #18 converts it rather than re-deriving it",
    ),
    Artefact(
        "deepcpf1",
        f"{SCORES_ROOT}/deepCpf1/weights/Seq_deepCpf1_weights.h5",
        "repo",
        True,
        "Keras HDF5 weights, transposed into the PyTorch SeqDeepCpf1 at load",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/base_model.pkl",
        "repo",
        True,
        "per-mutation base model; Predict.get_base_model()",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/guideseq_data.pkl",
        "repo",
        True,
        "GUIDE-seq training frame; Predict.get_guideseq_data()",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/gspred.pkl",
        "repo",
        True,
        "cached GUIDE-seq base-model predictions; Predict.get_preds_guideseq()",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/cd33.pkl",
        "repo",
        True,
        "CD33 training data; Predict.get_cd33()",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/calibration_models.pkl",
        "repo",
        True,
        "the final calibration applied to linear-raw-stacker",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/aggregation_model.pkl",
        "repo",
        False,
        "guide-level aggregation; Predict(init_models=True) never loads it",
    ),
    Artefact(
        "elevationon",
        f"{SCORES_ROOT}/elevation/models/hmg_data.pkl",
        "repo",
        False,
        "Hsu/HMG evaluation data, used only by the upstream prediction tests",
    ),
    Artefact(
        "plmcrispr",
        f"{SCORES_ROOT}/plm_crispr/models/100.pt",
        "repo",
        True,
        "the network itself, saved with torch.save(net) and loaded with "
        "weights_only=False - the arbitrary-code-execution path #23 removes",
    ),
    Artefact(
        "plmcrispr",
        f"{SCORES_ROOT}/plm_crispr/models/SpCas9.esm.pt",
        "repo",
        True,
        "ESM protein embedding, read for cas_system 3 (SpCas9)",
    ),
    Artefact(
        "plmcrispr",
        f"{SCORES_ROOT}/plm_crispr/models/xCas9.esm.pt",
        "repo",
        True,
        "ESM protein embedding, read for cas_system 4 (xCas9)",
    ),
    Artefact(
        "crispron",
        f"{SCORES_ROOT}/crispron/data/model/energy_dics.pkl",
        "repo",
        True,
        "RNA/DNA nearest-neighbour energy tables for CRISPRspec; the one "
        "CRISPRon artefact that is not a TensorFlow graph",
    ),
    *_crispron_artefacts(),
    *_sgdesigner_artefacts(),
)


def sha256_of(path: str) -> Tuple[str, int]:
    """Hash a file, streaming it.

    Parameters
    ----------
    path : str
        Absolute path to the file.

    Returns
    -------
    tuple of (str, int)
        Hex digest and size in bytes.
    """
    digest = hashlib.sha256()
    size = 0
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(_CHUNK_SIZE)
            if not chunk:
                break
            digest.update(chunk)
            size += len(chunk)
    return digest.hexdigest(), size


def env_root() -> str:
    """Locate the directory ``rs3`` is installed in.

    The ``${CONDA_PREFIX}``-rooted entries are recorded relative to the parent of
    the ``rs3`` package, so the manifest does not hard-code an interpreter
    version into ``lib/python3.8/site-packages``.

    Returns
    -------
    str
        Absolute path to the site-packages directory holding ``rs3``.

    Raises
    ------
    RuntimeError
        If ``rs3`` is not importable, which means this is not
        ``crisprhawk-dev``.
    """
    spec = importlib.util.find_spec("rs3")
    if spec is None or spec.origin is None:
        raise RuntimeError(
            "rs3 is not installed in this interpreter: run this script inside "
            "crisprhawk-dev, the environment every capture runs in"
        )
    return os.path.dirname(os.path.dirname(os.path.abspath(spec.origin)))


def resolve(artefact: Artefact, repo: str, env: str) -> str:
    """Turn a manifest-relative path into an absolute one.

    Parameters
    ----------
    artefact : Artefact
        The entry to resolve.
    repo : str
        Absolute path to the repository root.
    env : str
        Absolute path to the site-packages directory holding ``rs3``.

    Returns
    -------
    str
        The absolute path on this machine.
    """
    base = repo if artefact.root == "repo" else env
    return os.path.join(base, artefact.relpath)


def manifest_path_of(artefact: Artefact) -> str:
    """Spell an entry's path the way the manifest records it.

    Parameters
    ----------
    artefact : Artefact
        The entry.

    Returns
    -------
    str
        A repository-relative path, or one under the ``${CONDA_PREFIX}`` token.
    """
    if artefact.root == "repo":
        return artefact.relpath
    return f"{ENV_TOKEN}/{artefact.relpath}"


def repo_root() -> str:
    """Return the repository root, from this file's location.

    Returns
    -------
    str
        Absolute path two directories above ``tests/reference``.
    """
    here = os.path.abspath(os.path.dirname(__file__))
    return os.path.dirname(os.path.dirname(here))


def _git(repo: str, *args: str) -> str:
    """Run a read-only git command in *repo* and return its stripped output.

    Parameters
    ----------
    repo : str
        Repository root to run in.
    *args : str
        Arguments after ``git``.

    Returns
    -------
    str
        Standard output, stripped; empty if git is unavailable or fails.
    """
    try:
        out = subprocess.run(
            ["git", "-C", repo, *args],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return ""
    return out.stdout.decode().strip()


def build_header(repo: str) -> List[str]:
    """Compose the manifest's comment header.

    Parameters
    ----------
    repo : str
        Repository root, used to read the current commit.

    Returns
    -------
    list of str
        Comment lines, without trailing newlines.
    """
    read = sum(1 for a in INVENTORY if a.read)
    commit = _git(repo, "rev-parse", "HEAD") or "not a git checkout"
    dirty = "dirty" if _git(repo, "status", "--porcelain") else "clean"
    return [
        "# CRISPR-HAWK reference vectors - model fingerprints (issue #13, action 13.2)",
        "#",
        f"# captured    : {datetime.now(timezone.utc).strftime('%Y-%m-%d')} (UTC)",
        f"# host        : {platform.platform()}",
        f"# python      : {platform.python_version()}",
        f"# repo commit : {commit} ({dirty})",
        f"# artefacts   : {len(INVENTORY)}, of which {read} are read on the "
        "on-target inference path",
        "#",
        "# Model artefacts only: the data a scorer loads. Source code is left to",
        "# git, which pins it already. sgdesigner/RNAfold is the one exception, a",
        "# committed x86-64 ELF whose behaviour no diff can show.",
        "#",
        f"# {ENV_TOKEN} is the site-packages directory of crisprhawk-dev. Those",
        "# entries ship inside the rs3 package and are in neither the repository",
        "# nor the Zenodo model catalogue.",
        "#",
        "# Verify:",
        "#   conda run -n crisprhawk-dev python tests/reference/fingerprint_models.py --check",
        "#   sha256sum -c --ignore-missing tests/data/reference/models.sha256",
        "#",
        "# These digests record what the reference score vectors were captured",
        "# against. A capture that disagrees with them is not comparable to them.",
        "# See tests/REFERENCE.md.",
    ]


def write_manifest(path: str, repo: str, env: str) -> int:
    """Hash every artefact and write the manifest.

    Parameters
    ----------
    path : str
        Where to write, relative to *repo* or absolute.
    repo : str
        Repository root.
    env : str
        Site-packages directory holding ``rs3``.

    Returns
    -------
    int
        ``0`` on success, ``1`` if any artefact is missing.
    """
    lines = build_header(repo)
    missing: List[str] = []
    score: Optional[str] = None
    for artefact in INVENTORY:
        absolute = resolve(artefact, repo, env)
        if not os.path.isfile(absolute):
            missing.append(manifest_path_of(artefact))
            continue
        if artefact.score != score:
            score = artefact.score
            lines += ["#", f"# ===== {score} =====".ljust(60, "="), "#"]
        digest, size = sha256_of(absolute)
        flag = "read" if artefact.read else "PRESENT BUT NOT READ"
        lines.append(
            f"#   {os.path.basename(artefact.relpath)}: {flag}, {size:,} bytes"
        )
        lines += textwrap.wrap(
            artefact.note,
            width=_NOTE_WIDTH,
            initial_indent="#     ",
            subsequent_indent="#     ",
        )
        lines.append(f"{digest}  {manifest_path_of(artefact)}")
    if missing:
        sys.stderr.write(
            "error: {} artefact(s) not on disk - run `crisprhawk search` once to "
            "download the Zenodo catalogue, or check the environment:\n".format(
                len(missing)
            )
        )
        for name in missing:
            sys.stderr.write(f"  {name}\n")
        return 1
    target = path if os.path.isabs(path) else os.path.join(repo, path)
    os.makedirs(os.path.dirname(target), exist_ok=True)
    with open(target, "w", encoding="utf-8") as handle:
        handle.write("\n".join(lines) + "\n")
    sys.stdout.write(f"{len(INVENTORY)} artefacts fingerprinted into {path}\n")
    return 0


def check_manifest(path: str, repo: str, env: str) -> int:
    """Re-hash every artefact and compare against the committed manifest.

    Parameters
    ----------
    path : str
        Manifest to check, relative to *repo* or absolute.
    repo : str
        Repository root.
    env : str
        Site-packages directory holding ``rs3``.

    Returns
    -------
    int
        ``0`` if every entry matches, ``1`` otherwise.
    """
    target = path if os.path.isabs(path) else os.path.join(repo, path)
    recorded = {}
    with open(target, encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("#") or not line.strip():
                continue
            digest, _, name = line.rstrip("\n").partition("  ")
            recorded[name] = digest
    problems: List[str] = []
    for artefact in INVENTORY:
        name = manifest_path_of(artefact)
        absolute = resolve(artefact, repo, env)
        if name not in recorded:
            problems.append(f"not in the manifest: {name}")
            continue
        if not os.path.isfile(absolute):
            problems.append(f"missing on disk: {name}")
            continue
        digest, _ = sha256_of(absolute)
        if digest != recorded[name]:
            problems.append(
                f"digest changed: {name}\n"
                f"    manifest {recorded[name]}\n"
                f"    on disk  {digest}"
            )
    extra = set(recorded) - {manifest_path_of(a) for a in INVENTORY}
    problems += [
        f"in the manifest but not in the inventory: {name}" for name in sorted(extra)
    ]
    if problems:
        sys.stderr.write("model fingerprint check FAILED\n")
        for problem in problems:
            sys.stderr.write(f"  {problem}\n")
        return 1
    sys.stdout.write(f"all {len(INVENTORY)} model artefacts match {path}\n")
    return 0


def main(argv: Optional[List[str]] = None) -> int:
    """Write or check the model fingerprint manifest.

    Parameters
    ----------
    argv : list of str, optional
        Command-line arguments; ``sys.argv[1:]`` when omitted.

    Returns
    -------
    int
        Process exit status.
    """
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--check",
        action="store_true",
        help="verify the files on disk against the committed manifest",
    )
    parser.add_argument(
        "--out",
        default=DEFAULT_MANIFEST,
        help=f"manifest path, relative to the repository root (default: {DEFAULT_MANIFEST})",
    )
    args = parser.parse_args(argv)
    repo = repo_root()
    env = env_root()
    if args.check:
        return check_manifest(args.out, repo, env)
    return write_manifest(args.out, repo, env)


if __name__ == "__main__":
    sys.exit(main())
