"""Write a model archive and its provenance in one call.

Every port in milestone v0.3.0 performs the same one-time act: load a frozen
model in the only runtime that can still open it, pull the weights out as plain
arrays, and write them somewhere the shipped code will read with
``allow_pickle=False``. This module is that act's single implementation, so that
the ports record the same fields and none of them invents its own.

The field set is CRISPRme2's, copied from
``src/crisprme2/scores/crispr_bulge_score/models/crispr_bulge_provenance.json``
rather than designed here:

===============  =======================================================
Block            Fields
===============  =======================================================
top level        ``model``, ``paper``, ``doi``
``upstream``     ``repository``, ``commit``, ``license``, ``license_file``
``sources``      one entry per source file: ``path``, ``sha256``
``converter``    ``python``, ``numpy``, and the framework that read the source
``archive``      ``file``, ``format_version``, ``bytes``, ``sha256``
``agreement``    the measured parity against the reference vectors of #13
===============  =======================================================

``agreement`` is the one block the converter cannot fill. The comparison happens
in the *target* environment, against ``tests/data/reference/``, once the port
exists — which is a different Python from the one that read the model. So there
are two entry points: :func:`write_archive` runs in the conversion environment
and records everything knowable there, and :func:`record_agreement` fills that
block in place afterwards. One file, two environments, one field set.

What this module guarantees
---------------------------
:func:`write_archive` reads its own output back before returning and asserts:

1. every array reloads under ``allow_pickle=False`` — an object array would make
   the shipped code refuse the file at read time, and the failure would surface
   in a user's run rather than here;
2. every array reloads with the dtype, shape and values it was written with;
3. the recorded ``bytes`` and ``sha256`` describe the file now on disk.

:func:`record_agreement` re-hashes the archive before it writes, so a parity
figure can never be attached to an archive that has since been rebuilt.

Scope
-----
This module is a developer tool. It is excluded from the wheel and the sdist,
nothing under ``src/`` or ``tests/`` imports it, and it is never run in CI. Its
syntax is Python 3.7 compatible and it uses no NumPy newer than 1.15.2, because
the oldest conversion environment is ``sk020``: Python 3.7.12, NumPy 1.15.2.

Note
----
The ``sha256`` under ``archive`` identifies the *file*, not the arrays in it.
Writing the same arrays under NumPy 1.15.2 and under NumPy 1.24.4 gives
different bytes — zip container and compression metadata differ — while the
array payloads hash identically. Nothing should treat the archive hash as a data
fingerprint; that is what ``sources`` and ``agreement`` are for.
"""

import hashlib
import json
import os
import sys
import tempfile

from typing import IO, Any, Callable, Dict, List, Mapping, Optional, Sequence

import numpy as np

#: Version stamped into every archive's provenance. Raise it only when the
#: *layout* of an archive changes in a way a reader must know about, not when a
#: model is reconverted.
ARCHIVE_FORMAT_VERSION = 1

#: Suffix appended to an archive's stem to name its provenance file, following
#: CRISPRme2: ``crispr_bulge.npz`` beside ``crispr_bulge_provenance.json``.
PROVENANCE_SUFFIX = "_provenance.json"

#: Extension every archive must use.
ARCHIVE_SUFFIX = ".npz"

#: Fields the caller must supply at the top level.
REQUIRED_TOP = ("model", "paper", "doi")

#: Fields the caller must supply under ``upstream``. ``commit`` may be the empty
#: string for a score whose upstream has no repository, but the key is never
#: absent: a reader must be able to tell "no commit" from "nobody recorded one".
REQUIRED_UPSTREAM = ("repository", "commit", "license", "license_file")

#: Keys :func:`write_archive` fills from the running interpreter. A caller that
#: passes one of these is overriding the truth about its own environment, which
#: defeats the purpose of recording it.
MEASURED_CONVERTER_KEYS = ("python", "numpy")

#: Fields :func:`record_agreement` must be given. The names are
#: ``tests/parity.py``'s, so a port can hand over a ``ColumnReport``'s values
#: without translating them.
REQUIRED_AGREEMENT = (
    "reference",
    "rows",
    "agree",
    "exact",
    "max_abs",
    "max_rel",
    "mismatches",
    "tolerance",
    "measured_by",
)

#: Array names ``numpy.savez_compressed`` cannot accept, because they collide
#: with its own parameters.
#:
#: ``file`` is its positional argument. ``allow_pickle`` became a keyword-only
#: parameter in NumPy 2: the signature is ``(file, *args, **kwds)`` under 1.15.2,
#: 1.24.4 and 1.26.4, where an array of that name survives, but
#: ``(file, *args, allow_pickle=True, **kwds)`` under 2.2.6, where it is
#: swallowed as the flag and the archive is written *empty* — measured, not
#: inferred.
#:
#: :func:`_verify_roundtrip` would catch that anyway, since the reloaded names
#: would not match the names written. Refusing the name up front only turns an
#: "archive holds [] but ['allow_pickle'] was written" into an error that says
#: what to do about it.
RESERVED_ARRAY_NAMES = ("file", "allow_pickle")

#: Bytes read per block when hashing a file.
_HASH_BLOCK = 1 << 20


def sha256_file(path: str) -> str:
    """Hash a file's contents.

    Parameters
    ----------
    path : str
        File to hash.

    Returns
    -------
    str
        Lowercase hexadecimal SHA-256 digest.
    """
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(_HASH_BLOCK), b""):
            digest.update(block)
    return digest.hexdigest()


def _arrays_equal(left: np.ndarray, right: np.ndarray) -> bool:
    """Compare two arrays, counting ``nan`` as equal to ``nan``.

    A model's weights can legitimately contain ``nan``; ``numpy.array_equal``
    would call such an array unequal to itself and turn a correct round-trip
    into a spurious failure.

    Parameters
    ----------
    left, right : numpy.ndarray
        Arrays to compare.

    Returns
    -------
    bool
        True when dtype, shape and every element agree.
    """
    if left.dtype != right.dtype or left.shape != right.shape:
        return False
    if left.dtype.kind in "fc":
        both_nan = np.isnan(left) & np.isnan(right)
        return bool(np.all(np.equal(left, right) | both_nan))
    return bool(np.array_equal(left, right))


def _check_arrays(arrays: Mapping[str, np.ndarray]) -> None:
    """Reject anything that cannot survive an ``allow_pickle=False`` read.

    Checked before writing rather than after, so the error names the offending
    array instead of arriving as an opaque reload failure.

    Parameters
    ----------
    arrays : mapping of str to numpy.ndarray
        The arrays to be archived.

    Raises
    ------
    ValueError
        If there are no arrays, a name is unusable, or an array has object
        dtype.
    TypeError
        If a value is not a ``numpy.ndarray``.
    """
    if not arrays:
        raise ValueError("refusing to write an archive with no arrays")
    for name in sorted(arrays):
        if not name or not isinstance(name, str):
            raise ValueError("array names must be non-empty strings")
        if name in RESERVED_ARRAY_NAMES:
            raise ValueError(
                "array name {!r} collides with a numpy.savez_compressed "
                "parameter and would not reach the archive; rename it".format(name)
            )
        if "/" in name or name.endswith(ARCHIVE_SUFFIX):
            raise ValueError("array name {!r} is not a plain key".format(name))
        array = arrays[name]
        if not isinstance(array, np.ndarray):
            raise TypeError(
                "array {!r} is {}, not numpy.ndarray; convert it in the "
                "converter, where the conversion can be reviewed".format(
                    name, type(array).__name__
                )
            )
        if array.dtype.hasobject:
            raise ValueError(
                "array {!r} has object dtype, which can only be stored by "
                "pickling; the shipped code reads with allow_pickle=False and "
                "would refuse the archive".format(name)
            )


def _check_metadata(
    upstream: Mapping[str, str],
    converter: Mapping[str, str],
    sources: Sequence[str],
) -> None:
    """Reject incomplete or self-contradicting provenance.

    Parameters
    ----------
    upstream : mapping of str to str
        The ``upstream`` block the caller supplied.
    converter : mapping of str to str
        Extra converter versions the caller supplied.
    sources : sequence of str
        Paths of the files the model was read from.

    Raises
    ------
    ValueError
        If a required ``upstream`` field is missing, if ``converter`` tries to
        set a measured key, or if ``sources`` is empty.
    """
    missing = [key for key in REQUIRED_UPSTREAM if key not in upstream]
    if missing:
        raise ValueError("upstream is missing {}".format(", ".join(missing)))
    clashing = [key for key in MEASURED_CONVERTER_KEYS if key in converter]
    if clashing:
        raise ValueError(
            "converter must not set {}: these are read from the interpreter "
            "doing the conversion, which is the fact worth recording".format(
                ", ".join(clashing)
            )
        )
    if not sources:
        raise ValueError(
            "refusing to write an archive with no sources: an archive whose "
            "origin is unrecorded cannot be audited"
        )


def _describe_sources(
    sources: Sequence[str], source_root: Optional[str]
) -> List[Dict[str, str]]:
    """Hash each source file and record it.

    Parameters
    ----------
    sources : sequence of str
        Paths of the files the model was read from.
    source_root : str or None
        When given, paths are recorded relative to it, so the provenance does
        not carry one machine's directory layout.

    Returns
    -------
    list of dict
        One ``{"path": ..., "sha256": ...}`` per source, in the given order.

    Raises
    ------
    IOError
        If a source file does not exist.
    """
    described = []
    for path in sources:
        if not os.path.isfile(path):
            raise IOError("source does not exist: {}".format(path))
        recorded = os.path.relpath(path, source_root) if source_root else path
        described.append(
            {"path": recorded.replace(os.sep, "/"), "sha256": sha256_file(path)}
        )
    return described


def _write_atomically(path: str, write: Callable[[IO[bytes]], Any]) -> None:
    """Write a file through a temporary name in the same directory.

    A conversion that dies halfway should leave no archive at all rather than a
    truncated one that a later reader mistakes for finished work.

    Parameters
    ----------
    path : str
        Final path.
    write : callable
        Called with the open binary handle of the temporary file. Its return
        value is ignored, which is why it is not constrained to ``None``:
        ``stream.write`` returns a byte count.
    """
    directory = os.path.dirname(os.path.abspath(path))
    if directory and not os.path.isdir(directory):
        os.makedirs(directory)
    handle, temporary = tempfile.mkstemp(dir=directory, suffix=".tmp")
    try:
        with os.fdopen(handle, "wb") as stream:
            write(stream)
            stream.flush()
            os.fsync(stream.fileno())
        os.replace(temporary, path)
    except BaseException:
        if os.path.exists(temporary):
            os.remove(temporary)
        raise


def _verify_roundtrip(path: str, arrays: Mapping[str, np.ndarray]) -> None:
    """Read the archive back and assert it holds what was written.

    Parameters
    ----------
    path : str
        The archive just written.
    arrays : mapping of str to numpy.ndarray
        What it should contain.

    Raises
    ------
    ValueError
        If the archive does not reload, or reloads as something else.
    """
    try:
        with np.load(path, allow_pickle=False) as loaded:
            names = sorted(loaded.files)
            if names != sorted(arrays):
                raise ValueError(
                    "archive holds {} but {} was written".format(names, sorted(arrays))
                )
            for name in names:
                if not _arrays_equal(loaded[name], arrays[name]):
                    raise ValueError(
                        "array {!r} did not survive the round trip: wrote "
                        "{}{}, read {}{}".format(
                            name,
                            arrays[name].dtype,
                            arrays[name].shape,
                            loaded[name].dtype,
                            loaded[name].shape,
                        )
                    )
    except ValueError:
        raise
    except Exception as error:
        raise ValueError(
            "archive {} does not reload with allow_pickle=False: {}: {}".format(
                path, type(error).__name__, error
            )
        )


def provenance_path(archive: str) -> str:
    """Name the provenance file that belongs beside an archive.

    Parameters
    ----------
    archive : str
        Path of the ``.npz``.

    Returns
    -------
    str
        Path of its provenance JSON.
    """
    stem = (
        archive[: -len(ARCHIVE_SUFFIX)] if archive.endswith(ARCHIVE_SUFFIX) else archive
    )
    return stem + PROVENANCE_SUFFIX


def write_archive(
    destination: str,
    arrays: Mapping[str, np.ndarray],
    model: str,
    paper: str,
    doi: str,
    upstream: Mapping[str, str],
    sources: Sequence[str],
    converter: Optional[Mapping[str, str]] = None,
    source_root: Optional[str] = None,
) -> str:
    """Write a model archive and its provenance, and verify both.

    Parameters
    ----------
    destination : str
        Path of the ``.npz`` to write. Its provenance goes beside it, named by
        :func:`provenance_path`.
    arrays : mapping of str to numpy.ndarray
        The weights, as plain arrays. Object dtype is refused.
    model : str
        What the model is, in a sentence.
    paper : str
        Full citation of the paper it comes from.
    doi : str
        DOI of that paper.
    upstream : mapping of str to str
        ``repository``, ``commit``, ``license`` and ``license_file``.
    sources : sequence of str
        Paths of the files the arrays were read from. Each is hashed.
    converter : mapping of str to str, optional
        Versions of the frameworks that read the sources, for example
        ``{"keras_version_of_sources": "2.12.0", "h5py": "3.12.1"}``. ``python``
        and ``numpy`` are measured here and must not be given.
    source_root : str, optional
        Record source paths relative to this directory.

    Returns
    -------
    str
        Path of the provenance file written.

    Raises
    ------
    ValueError
        If the arrays or the metadata are unusable, or if the archive fails any
        of the three checks this module guarantees.
    TypeError
        If a value in *arrays* is not a ``numpy.ndarray``.

    Examples
    --------
    >>> import numpy as np
    >>> path = write_archive(  # doctest: +SKIP
    ...     "models/deepcpf1.npz",
    ...     {"conv_kernel": np.zeros((5, 4, 80), dtype=np.float32)},
    ...     model="DeepCpf1 sequence-only regressor",
    ...     paper="Kim HK, et al. Nature Biotechnology 36:239-241 (2018)",
    ...     doi="10.1038/nbt.4061",
    ...     upstream={
    ...         "repository": "https://github.com/MyungjaeSong/Paired-Library",
    ...         "commit": "",
    ...         "license": "MIT",
    ...         "license_file": "LICENSE-DeepCpf1.txt",
    ...     },
    ...     sources=["weights/Seq_deepCpf1_weights.h5"],
    ...     converter={"h5py": "3.7.0"},
    ... )
    """
    converter = dict(converter or {})
    _check_arrays(arrays)
    _check_metadata(upstream, converter, sources)
    if not destination.endswith(ARCHIVE_SUFFIX):
        raise ValueError(
            "archive must be named {}, got {!r}".format(ARCHIVE_SUFFIX, destination)
        )

    described_sources = _describe_sources(sources, source_root)
    # The ignore below is unavoidable: NumPy 2's stub declares
    # ``savez_compressed(file, *args, allow_pickle=True, **kwds)``, so a checker
    # reads the first keyword as that flag. Passing arrays by keyword is the
    # only API there is; RESERVED_ARRAY_NAMES keeps the two colliding names out,
    # which is the part a checker cannot see.
    _write_atomically(
        destination,
        lambda stream: np.savez_compressed(stream, **dict(arrays)),  # type: ignore[arg-type]
    )
    _verify_roundtrip(destination, arrays)

    size = os.path.getsize(destination)
    digest = sha256_file(destination)
    converter["python"] = sys.version.split()[0]
    converter["numpy"] = np.__version__
    record = {
        "model": model,
        "paper": paper,
        "doi": doi,
        "upstream": dict(upstream),
        "sources": described_sources,
        "converter": converter,
        "archive": {
            "file": os.path.basename(destination),
            "format_version": ARCHIVE_FORMAT_VERSION,
            "bytes": size,
            "sha256": digest,
        },
        "agreement": None,
    }

    target = provenance_path(destination)
    _write_atomically(
        target,
        lambda stream: stream.write(
            (json.dumps(record, indent=2) + "\n").encode("utf-8")
        ),
    )

    # Third guarantee: the recorded size and digest describe the file that is
    # now on disk, not the one we believed we were writing.
    if os.path.getsize(destination) != size or sha256_file(destination) != digest:
        raise ValueError(
            "archive {} changed while it was described".format(destination)
        )
    return target


def record_agreement(provenance: str, agreement: Mapping[str, Any]) -> None:
    """Fill a provenance file's ``agreement`` block, leaving the rest alone.

    Called from the target environment, once the ported score can be compared
    against the reference vectors frozen in #13. The archive is re-hashed first,
    so a parity figure cannot be attached to an archive that has since been
    rebuilt.

    Parameters
    ----------
    provenance : str
        Path of the provenance file to update.
    agreement : mapping
        At least the keys in :data:`REQUIRED_AGREEMENT`. Extra keys are kept.

    Raises
    ------
    ValueError
        If a required key is missing, or if the archive beside the provenance
        no longer matches what it records.
    IOError
        If the archive named by the provenance is not beside it.
    """
    with open(provenance, "rb") as handle:
        record = json.loads(handle.read().decode("utf-8"))

    missing = [key for key in REQUIRED_AGREEMENT if key not in agreement]
    if missing:
        raise ValueError("agreement is missing {}".format(", ".join(missing)))

    archive = os.path.join(
        os.path.dirname(os.path.abspath(provenance)), record["archive"]["file"]
    )
    if not os.path.isfile(archive):
        raise IOError(
            "archive named by {} is not beside it: {}".format(provenance, archive)
        )
    if sha256_file(archive) != record["archive"]["sha256"]:
        raise ValueError(
            "archive {} no longer matches the sha256 in {}; reconvert and "
            "re-measure rather than recording agreement for a stale file".format(
                archive, provenance
            )
        )

    record["agreement"] = dict(agreement)
    _write_atomically(
        provenance,
        lambda stream: stream.write(
            (json.dumps(record, indent=2) + "\n").encode("utf-8")
        ),
    )
