"""The file format the reference score vectors are written in, and its provenance.

Issue #13, action 13.4. Four capture actions and ``tests/parity.py`` all read and
write this format, so it is defined once, with a round-trip test, before any of
them exists.

Numeric fidelity
----------------
Scores are stored as ``repr(float)``. The issue asks for 17 significant digits;
``repr`` is stronger and shorter - since Python 3.1 it emits the shortest string
that round-trips to the identical double, so ``float(repr(x)) is bit-for-bit x``
for every finite value, subnormals and signed zeros included. :func:`write_scores`
asserts that round trip for every cell before the file is written, so a format
bug cannot produce a silently lossy vector.

Feature matrices are stored as ``float64`` in a compressed ``.npz`` and read back
with ``allow_pickle=False``. Text at ``repr`` would be bit-exact too, but 3,570
rows by 632 columns is roughly 45 MB of it, against about a megabyte compressed.

Cells that are not numbers
--------------------------
Two kinds, both of which the reference set has to be able to hold:

``nan``
    An out-of-domain row. ``cfdon`` returns ``[np.nan] * len(guides)`` when a
    position group has no reference guide (``crisprhawk_scores.py:81``) and
    ``elevationon`` takes the same path, which 57 rows of the guide set reach.
    A port that turned those into ``0.0`` would be wrong, and the vectors have to
    be able to say so.
``!ExceptionName``
    A scorer that refused the row. A non-23-nt guide makes ``rs3`` raise while
    Azimuth silently mis-featurises - defect #24 - and a reference set that could
    not record the raise would be unable to tell a port that reproduced the
    behaviour from one that changed it.

Writes are atomic
-----------------
Every write goes to a temporary file in the destination directory and is renamed
into place, and the row count is recorded in the provenance and checked on read.
A capture that dies partway therefore leaves either the previous file or nothing
- never a truncated vector that reads as complete. This is not hypothetical:
``crisprhawk search`` segfaults on roughly one run in five in ``crisprhawk-dev``.
"""

import hashlib
import json
import os
import platform
import subprocess
import sys
import tempfile
from datetime import datetime, timezone
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple, Union

import numpy as np

try:  # Python 3.8 ships importlib.metadata; keep the import tolerant anyway
    from importlib import metadata as importlib_metadata
except ImportError:  # pragma: no cover - not reachable on 3.8+
    import importlib_metadata  # type: ignore

#: Prefix marking a cell whose scorer raised rather than returning a number.
#: '!' cannot begin a float literal, so a cell is unambiguous without quoting.
RAISED_PREFIX = "!"

#: Column that keys every row: the stable identifier from guides.tsv, not
#: ``Guide.guide_id``, which embeds a haplotype id.
KEY_COLUMN = "ref_id"

#: Opens every comment line of a vector TSV, including the provenance block.
COMMENT = "#"

#: Marks the provenance block inside the comment header, so a reader can find it
#: without parsing prose.
PROVENANCE_OPEN = "# --- provenance ---"
PROVENANCE_CLOSE = "# --- end provenance ---"

#: Packages whose version decides each score's output, read at runtime rather
#: than from a conda query: 71 of the 99 packages in crisprhawk-dev came from
#: PyPI and do not appear in `conda list --explicit`.
SCORE_PACKAGES: Dict[str, Tuple[str, ...]] = {
    "azimuth": ("scikit-learn", "numpy", "pandas", "biopython"),
    "rs3": ("lightgbm", "sglearn", "rs3", "seqfold", "numpy", "pandas", "biopython"),
    "deepcpf1": ("torch", "h5py", "numpy"),
    "plmcrispr": ("torch", "numpy"),
    "cfdon": (),
    "elevationon": ("scikit-learn", "numpy", "pandas", "scipy"),
    "crispron": ("tensorflow", "numpy"),
    "sgdesigner": ("scikit-learn", "xgboost", "joblib", "numpy", "scipy"),
}

#: Environment each column is computed in. CRISPRon and sgDesigner are reached by
#: `conda run` from crisprhawk-dev, so their package versions cannot be read in
#: the capturing interpreter and are recorded from their own environment. The
#: CRISPRon and sgDesigner entries cover their intermediate columns too, since
#: those come out of the same pipeline run.
SCORE_ENVIRONMENTS: Dict[str, str] = {
    "azimuth": "crisprhawk-dev",
    "rs3": "crisprhawk-dev",
    "deepcpf1": "crisprhawk-dev",
    "plmcrispr": "crisprhawk-dev",
    "cfdon": "crisprhawk-dev",
    "elevationon": "crisprhawk-dev",
    "crispron": "crispron-crisprhawk",
    "crispron_raw": "crispron-crisprhawk",
    "RNA_DNA_eng": "crispron-crisprhawk",
    "RNA_DNA_eng_weighted": "crispron-crisprhawk",
    "DNA_DNA_opening": "crispron-crisprhawk",
    "spacer_self_fold": "crispron-crisprhawk",
    "CRISPRoff_score": "crispron-crisprhawk",
    "sgdesigner": "sgdesigner-crisprhawk",
    "sgdesigner_probability": "sgdesigner-crisprhawk",
    "sgdesigner_svm": "sgdesigner-crisprhawk",
    "sgdesigner_xgboost": "sgdesigner-crisprhawk",
    "sgdesigner_label": "sgdesigner-crisprhawk",
}


def encode_cell(value: Union[float, str]) -> str:
    """Render one score for the file.

    Parameters
    ----------
    value : float or str
        A score, or an exception class name for a row the scorer refused. A name
        may be given with or without the :data:`RAISED_PREFIX`.

    Returns
    -------
    str
        ``repr`` of the float, or the prefixed exception name.

    Raises
    ------
    ValueError
        If a finite float does not survive its own ``repr``, which would mean the
        format is lossy.
    """
    if isinstance(value, str):
        name = value[len(RAISED_PREFIX) :] if value.startswith(RAISED_PREFIX) else value
        if not name:
            raise ValueError("an exception cell needs a class name")
        return f"{RAISED_PREFIX}{name}"
    number = float(value)
    text = repr(number)
    if number == number and float(text) != number:  # not NaN, and lossy
        raise ValueError(f"{number!r} does not survive repr: {text!r}")
    return text


def decode_cell(text: str) -> Union[float, str]:
    """Read back what :func:`encode_cell` wrote.

    Parameters
    ----------
    text : str
        One cell.

    Returns
    -------
    float or str
        The float, or the exception name with its prefix kept so that a caller
        can tell a refusal from a number by type alone.
    """
    return text if text.startswith(RAISED_PREFIX) else float(text)


def raised_name(cell: Union[float, str]) -> Optional[str]:
    """Return the exception class a cell names, or ``None`` if it is a number.

    Accepts the name with or without :data:`RAISED_PREFIX`, because a capture
    writes what ``type(error).__name__`` gave it while a file always reads back
    prefixed. Without this the two spellings would compare unequal.

    Parameters
    ----------
    cell : float or str
        A cell, as written or as read.

    Returns
    -------
    str or None
        The bare class name, or ``None`` for a numeric cell.
    """
    if not isinstance(cell, str):
        return None
    return cell[len(RAISED_PREFIX) :] if cell.startswith(RAISED_PREFIX) else cell


def same_cell(left: Union[float, str], right: Union[float, str]) -> bool:
    """Whether two cells agree, treating ``NaN`` as equal to ``NaN``.

    ``nan != nan`` under IEEE-754, but two vectors that both say "out of domain"
    for a row do agree, and a comparison that called that a divergence would
    report 57 false positives on this guide set.

    A refusal is compared by class name, so the spelling a capture used and the
    spelling the file returns are the same cell.

    Parameters
    ----------
    left, right : float or str
        The cells to compare.

    Returns
    -------
    bool
        True when both name the same exception, both are ``NaN``, or the floats
        are equal.
    """
    left_raised, right_raised = raised_name(left), raised_name(right)
    if left_raised is not None or right_raised is not None:
        return left_raised == right_raised
    return True if left != left and right != right else left == right


def _git(repo: str, *args: str) -> str:
    """Run a read-only git command in *repo*, returning '' on any failure.

    Parameters
    ----------
    repo : str
        Repository root.
    *args : str
        Arguments after ``git``.

    Returns
    -------
    str
        Standard output, stripped.
    """
    try:
        done = subprocess.run(
            ["git", "-C", repo, *args],
            check=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.DEVNULL,
        )
    except (OSError, subprocess.CalledProcessError):
        return ""
    return done.stdout.decode().strip()


def sha256_of(path: str) -> str:
    """Digest a file.

    Parameters
    ----------
    path : str
        Absolute path.

    Returns
    -------
    str
        Hex digest, or '' if the file is absent.
    """
    if not os.path.isfile(path):
        return ""
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def package_versions(scores: Iterable[str]) -> Dict[str, Optional[str]]:
    """Resolve the installed version of every package *scores* depend on.

    Read from ``importlib.metadata`` in the interpreter doing the capture, which
    is the only place the truth lives: most of ``crisprhawk-dev`` was installed
    by pip and is invisible to conda.

    A package that belongs to another environment - TensorFlow for CRISPRon,
    xgboost for sgDesigner - resolves to ``None`` here and is recorded by the
    capture that can see it.

    Parameters
    ----------
    scores : Iterable[str]
        Score names, keys of :data:`SCORE_PACKAGES`.

    Returns
    -------
    dict
        Package name to version, or ``None`` when not installed here.
    """
    wanted = {pkg for score in scores for pkg in SCORE_PACKAGES.get(score, ())}
    versions: Dict[str, Optional[str]] = {}
    for name in sorted(wanted):
        try:
            versions[name] = importlib_metadata.version(name)
        except importlib_metadata.PackageNotFoundError:
            versions[name] = None
    return versions


def build_provenance(
    scores: Sequence[str],
    row_count: int,
    repo: str,
    guides_path: str = "tests/data/reference/guides.tsv",
    models_path: str = "tests/data/reference/models.sha256",
    environment: Optional[str] = None,
    extra: Optional[Dict[str, Any]] = None,
) -> Dict[str, Any]:
    """Assemble the block every vector file carries.

    Parameters
    ----------
    scores : Sequence[str]
        The scores the file holds, in column order.
    row_count : int
        How many rows follow. Checked on read, so a truncated file is caught.
    repo : str
        Repository root, used for the commit and the input digests.
    guides_path : str, optional
        Guide set the values were computed over, relative to *repo*.
    models_path : str, optional
        Model fingerprint manifest, relative to *repo*.
    environment : str, optional
        Conda environment name; inferred from the interpreter prefix when
        omitted.
    extra : dict, optional
        Anything the individual capture wants to add.

    Returns
    -------
    dict
        The provenance, JSON-serialisable and ordered for readability.
    """
    provenance: Dict[str, Any] = {
        "scores": list(scores),
        "rows": row_count,
        "captured": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "environment": environment or os.path.basename(sys.prefix),
        "score_environments": {s: SCORE_ENVIRONMENTS.get(s, "") for s in scores},
        "python": platform.python_version(),
        "platform": platform.platform(),
        "packages": package_versions(scores),
        "inputs": {
            guides_path: sha256_of(os.path.join(repo, guides_path)),
            models_path: sha256_of(os.path.join(repo, models_path)),
        },
        "commit": _git(repo, "rev-parse", "HEAD") or "not a git checkout",
        "dirty": bool(_git(repo, "status", "--porcelain")),
    }
    if extra:
        provenance["extra"] = extra
    return provenance


def _provenance_lines(provenance: Dict[str, Any]) -> List[str]:
    """Render the provenance as comment lines.

    Parameters
    ----------
    provenance : dict
        The block.

    Returns
    -------
    list of str
        Comment lines, delimited so a reader can recover the JSON exactly.
    """
    body = json.dumps(provenance, indent=2, sort_keys=False)
    return [
        PROVENANCE_OPEN,
        *[f"{COMMENT} {line}" for line in body.split("\n")],
        PROVENANCE_CLOSE,
    ]


def _parse_provenance(lines: Sequence[str]) -> Dict[str, Any]:
    """Recover the provenance from a file's comment header.

    Parameters
    ----------
    lines : Sequence[str]
        Every comment line of the file, in order.

    Returns
    -------
    dict
        The block, or an empty dict if the file carries none.
    """
    try:
        start = lines.index(PROVENANCE_OPEN) + 1
        stop = lines.index(PROVENANCE_CLOSE)
    except ValueError:
        return {}
    body = "\n".join(line[len(COMMENT) + 1 :] for line in lines[start:stop])
    parsed: Dict[str, Any] = json.loads(body)
    return parsed


def _write_atomic(path: str, text: str) -> None:
    """Write *text* to *path* so that a partial write is never visible.

    Parameters
    ----------
    path : str
        Destination.
    text : str
        Complete file contents.
    """
    folder = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(folder, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        "w", encoding="utf-8", dir=folder, delete=False, suffix=".partial"
    )
    try:
        with handle:
            handle.write(text)
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(handle.name, path)
    except BaseException:
        os.unlink(handle.name)
        raise


def write_scores(
    path: str,
    scores: Sequence[str],
    rows: Sequence[Dict[str, Union[float, str]]],
    provenance: Dict[str, Any],
    notes: Sequence[str] = (),
) -> None:
    """Write a score vector file.

    Parameters
    ----------
    path : str
        Destination.
    scores : Sequence[str]
        Score column names, in order.
    rows : Sequence[dict]
        One dict per row: :data:`KEY_COLUMN` plus one entry per score.
    provenance : dict
        From :func:`build_provenance`. Its ``rows`` must match *rows*.
    notes : Sequence[str], optional
        Extra comment lines placed above the provenance.

    Raises
    ------
    ValueError
        If the provenance disagrees with the rows, a row is missing a column, or
        a value does not survive its own ``repr``.
    """
    if provenance.get("rows") != len(rows):
        raise ValueError(
            f"provenance says {provenance.get('rows')} rows, got {len(rows)}"
        )
    if list(provenance.get("scores", ())) != list(scores):
        raise ValueError("provenance scores do not match the columns being written")
    lines = [
        f"{COMMENT} CRISPR-HAWK reference score vectors (issue #13)",
        COMMENT,
        f"{COMMENT} Values are repr() of a float and round-trip bit-exactly. 'nan' is an",
        f"{COMMENT} out-of-domain row, not a missing one. A cell beginning '{RAISED_PREFIX}' names the",
        f"{COMMENT} exception the scorer raised for that guide.",
        COMMENT,
        *[f"{COMMENT} {note}" for note in notes],
        *([COMMENT] if notes else []),
        *_provenance_lines(provenance),
        "\t".join([KEY_COLUMN, *scores]),
    ]
    for row in rows:
        try:
            cells = [row[KEY_COLUMN]] + [encode_cell(row[score]) for score in scores]
        except KeyError as missing:
            raise ValueError(f"row {row.get(KEY_COLUMN)!r} has no {missing}") from None
        lines.append("\t".join(str(cell) for cell in cells))
    _write_atomic(path, "\n".join(lines) + "\n")


def read_scores(
    path: str,
) -> Tuple[List[str], List[Dict[str, Union[float, str]]], Dict[str, Any]]:
    """Read a score vector file.

    Parameters
    ----------
    path : str
        The file.

    Returns
    -------
    tuple
        The score column names, the rows, and the provenance.

    Raises
    ------
    ValueError
        If the row count disagrees with the provenance, which is how a write
        interrupted partway is detected.
    """
    comments: List[str] = []
    header: Optional[List[str]] = None
    rows: List[Dict[str, Union[float, str]]] = []
    with open(path, encoding="utf-8") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(COMMENT):
                comments.append(line)
                continue
            fields = line.split("\t")
            if header is None:
                header = fields
                continue
            row: Dict[str, Union[float, str]] = {KEY_COLUMN: fields[0]}
            for name, cell in zip(header[1:], fields[1:]):
                row[name] = decode_cell(cell)
            rows.append(row)
    provenance = _parse_provenance(comments)
    if header is None:
        raise ValueError(f"{path} has no header row")
    expected = provenance.get("rows")
    if expected is not None and expected != len(rows):
        raise ValueError(
            f"{path} is truncated: provenance says {expected} rows, found {len(rows)}"
        )
    return header[1:], rows, provenance


def write_features(
    path: str,
    matrix: np.ndarray,
    names: Sequence[str],
    provenance: Dict[str, Any],
) -> None:
    """Write a feature matrix and the metadata that makes it readable.

    The column **names** are the point of this file as much as the numbers are.
    ``sglearn`` builds its one-hot columns over ``nts = ['A', 'C', 'T', 'G']`` -
    not alphabetical - and matches them by name through a DataFrame, so a NumPy
    port that assembled columns in ``ACGT`` order would score every guide
    plausibly and wrongly. Only the committed order catches that.

    Parameters
    ----------
    path : str
        Destination ``.npz``. Metadata goes to a sibling ``.meta.json``.
    matrix : np.ndarray
        Rows by features. Cast to ``float64``.
    names : Sequence[str]
        One name per column.
    provenance : dict
        From :func:`build_provenance`.

    Raises
    ------
    ValueError
        If the matrix and the names disagree, or the provenance miscounts rows.
    """
    matrix = np.asarray(matrix, dtype=np.float64)
    if matrix.ndim != 2:
        raise ValueError(f"expected a 2-D matrix, got shape {matrix.shape}")
    if matrix.shape[1] != len(names):
        raise ValueError(f"{matrix.shape[1]} columns but {len(names)} names")
    if provenance.get("rows") != matrix.shape[0]:
        raise ValueError(
            f"provenance says {provenance.get('rows')} rows, matrix has "
            f"{matrix.shape[0]}"
        )
    folder = os.path.dirname(os.path.abspath(path)) or "."
    os.makedirs(folder, exist_ok=True)
    handle = tempfile.NamedTemporaryFile(
        dir=folder, delete=False, suffix=".npz.partial"
    )
    try:
        with handle:
            np.savez_compressed(handle, features=matrix)
        os.replace(handle.name, path)
    except BaseException:
        os.unlink(handle.name)
        raise
    _write_atomic(
        meta_path(path),
        json.dumps(
            {"names": list(names), "provenance": provenance}, indent=2, sort_keys=False
        )
        + "\n",
    )


def meta_path(path: str) -> str:
    """Return the metadata sidecar beside a feature archive.

    Parameters
    ----------
    path : str
        The ``.npz`` path.

    Returns
    -------
    str
        The ``.meta.json`` path.
    """
    base = path[: -len(".npz")] if path.endswith(".npz") else path
    return f"{base}.meta.json"


def read_features(path: str) -> Tuple[np.ndarray, List[str], Dict[str, Any]]:
    """Read a feature matrix, its column names and its provenance.

    Parameters
    ----------
    path : str
        The ``.npz`` path.

    Returns
    -------
    tuple
        The matrix (read-only), the column names, and the provenance.

    Raises
    ------
    ValueError
        If the matrix does not match its metadata.
    """
    with np.load(path, allow_pickle=False) as archive:
        matrix = archive["features"]
    with open(meta_path(path), encoding="utf-8") as handle:
        meta = json.load(handle)
    names = list(meta["names"])
    provenance = dict(meta["provenance"])
    if matrix.shape[1] != len(names):
        raise ValueError(f"{matrix.shape[1]} columns but {len(names)} names")
    if provenance.get("rows") != matrix.shape[0]:
        raise ValueError(
            f"{path} is truncated: provenance says {provenance.get('rows')} rows, "
            f"matrix has {matrix.shape[0]}"
        )
    matrix.setflags(write=False)
    return matrix, names, provenance
