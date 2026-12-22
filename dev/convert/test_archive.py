"""Tests for :mod:`archive`, on synthetic arrays only.

No real model is converted here: that is each port's job, and the issue's
non-goals say so explicitly. What is tested is the helper's own contract — the
three properties it guarantees, the inputs it must refuse, and that
:func:`archive.record_agreement` touches nothing but the block it is given.

Running it
----------
Only ``sk11`` has pytest; ``sk020`` and ``tf214`` are pinned environments with
42 and 271 conda packages and no test runner, and adding one would change the
environments this directory exists to preserve. So every test here is a plain
function with bare asserts, and the module carries its own runner::

    python dev/convert/test_archive.py          # any of the three environments
    python -m pytest dev/convert/test_archive.py    # sk11, which has pytest

``testpaths = ["tests"]`` in ``pyproject.toml`` keeps this file out of the
default suite either way.
"""

import copy
import json
import os
import shutil
import sys
import tempfile
import traceback

from typing import Any, Callable, Dict, Mapping, Optional, Tuple, Type

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import archive  # noqa: E402  - found via the line above, by design

#: Metadata every test reuses, so each test says only what it is about.
METADATA: Dict[str, Any] = {
    "model": "synthetic fixture, not a model",
    "paper": "No paper. This archive exists only to test the writer.",
    "doi": "10.0000/none",
    "upstream": {
        "repository": "https://example.invalid/none",
        "commit": "",
        "license": "none",
        "license_file": "none",
    },
}

#: Arrays covering the dtypes the ports will actually write: float weights,
#: float32 weights, integer index tables, and fixed-width byte strings.
ARRAYS: Dict[str, np.ndarray] = {
    "weights": np.arange(12, dtype=np.float64).reshape(3, 4),
    "kernel": np.linspace(-1.0, 1.0, 7, dtype=np.float32),
    "index": np.array([[1, 2], [3, 4]], dtype=np.int32),
    "alphabet": np.array([b"ACGT", b"TTTV"], dtype="S4"),
}

#: A complete agreement block, as a port would supply it.
AGREEMENT: Dict[str, Any] = {
    "reference": "tests/data/reference/scores_cpf1.tsv",
    "rows": 327,
    "agree": 327,
    "exact": 194,
    "max_abs": 7.62939453125e-06,
    "max_rel": 4.07e-07,
    "mismatches": 0,
    "tolerance": "1e-05 absolute, set by DeepCpf1's float32 inference",
    "measured_by": "python -m tests.parity --artifact scores_cpf1",
}


class _Workspace(object):
    """A throwaway directory that cleans itself up.

    Used instead of a pytest fixture, because this file must run where pytest
    is not installed.
    """

    def __enter__(self) -> str:
        """Make the directory.

        Returns
        -------
        str
            Its path.
        """
        self.path = tempfile.mkdtemp(prefix="archive-test-")
        return self.path

    def __exit__(self, *exc: Any) -> None:
        """Remove the directory and everything in it."""
        shutil.rmtree(self.path, ignore_errors=True)


def _write(
    workspace: str, arrays: Optional[Mapping[str, np.ndarray]] = None, **overrides: Any
) -> Tuple[str, str, Dict[str, Any]]:
    """Write a fixture archive.

    Parameters
    ----------
    workspace : str
        Directory to write into.
    arrays : mapping, optional
        Arrays to write. Defaults to :data:`ARRAYS`.
    **overrides
        Replace any argument of :func:`archive.write_archive`.

    Returns
    -------
    tuple of (str, str, dict)
        Archive path, provenance path, and the parsed provenance.
    """
    destination = os.path.join(workspace, "fixture.npz")
    source = os.path.join(workspace, "source.bin")
    with open(source, "wb") as handle:
        handle.write(b"not a real model")
    kwargs = dict(METADATA)
    kwargs.update({"sources": [source], "source_root": workspace})
    kwargs.update(overrides)
    provenance = archive.write_archive(
        destination, ARRAYS if arrays is None else arrays, **kwargs
    )
    with open(provenance) as handle:
        return destination, provenance, json.load(handle)


def _expect(
    error_type: Type[BaseException], call: Callable[..., Any], *args: Any, **kwargs: Any
) -> Any:
    """Assert that a call raises, and hand back the exception.

    Parameters
    ----------
    error_type : type
        The exception class expected. Must derive from ``BaseException``.
    call : callable
        What to call.

    Returns
    -------
    Exception
        The exception raised, so a test can check its message.
    """
    try:
        call(*args, **kwargs)
    except error_type as error:
        return error
    raise AssertionError(
        "expected {} from {}".format(
            error_type.__name__, getattr(call, "__name__", call)
        )
    )


# --------------------------------------------------------------------------
# The three guaranteed properties
# --------------------------------------------------------------------------


def test_arrays_reload_without_pickle() -> None:
    """Property 1: the archive opens with ``allow_pickle=False``."""
    with _Workspace() as workspace:
        destination, _, _ = _write(workspace)
        with np.load(destination, allow_pickle=False) as loaded:
            assert sorted(loaded.files) == sorted(ARRAYS), loaded.files


def test_dtype_shape_and_values_survive() -> None:
    """Property 2: every array comes back as it went in."""
    with _Workspace() as workspace:
        destination, _, _ = _write(workspace)
        with np.load(destination, allow_pickle=False) as loaded:
            for name, original in ARRAYS.items():
                got = loaded[name]
                assert got.dtype == original.dtype, (name, got.dtype)
                assert got.shape == original.shape, (name, got.shape)
                assert np.array_equal(got, original), name


def test_recorded_size_and_digest_describe_the_file() -> None:
    """Property 3: ``bytes`` and ``sha256`` are of the file on disk."""
    with _Workspace() as workspace:
        destination, _, record = _write(workspace)
        assert record["archive"]["bytes"] == os.path.getsize(destination)
        assert record["archive"]["sha256"] == archive.sha256_file(destination)
        assert record["archive"]["file"] == "fixture.npz"
        assert record["archive"]["format_version"] == archive.ARCHIVE_FORMAT_VERSION


def test_nan_weights_survive_the_round_trip() -> None:
    """``nan`` is a legitimate weight and must not fail the round-trip check."""
    with _Workspace() as workspace:
        arrays = {"weights": np.array([1.0, np.nan, -np.inf], dtype=np.float64)}
        destination, _, _ = _write(workspace, arrays=arrays)
        with np.load(destination, allow_pickle=False) as loaded:
            got = loaded["weights"]
        assert np.isnan(got[1]), got
        assert got[2] == -np.inf, got


# --------------------------------------------------------------------------
# What the writer refuses
# --------------------------------------------------------------------------


def test_object_dtype_is_refused() -> None:
    """An object array would force pickling, which the reader forbids."""
    with _Workspace() as workspace:
        arrays = {"weights": np.array([{"a": 1}, {"b": 2}], dtype=object)}
        error = _expect(ValueError, _write, workspace, arrays=arrays)
        assert "object dtype" in str(error), error
        assert not os.path.exists(os.path.join(workspace, "fixture.npz"))


def test_non_array_value_is_refused() -> None:
    """A list is not an array; converting it is the converter's decision."""
    with _Workspace() as workspace:
        error = _expect(TypeError, _write, workspace, arrays={"weights": [1, 2, 3]})
        assert "numpy.ndarray" in str(error), error


def test_reserved_array_names_are_refused() -> None:
    """Names that ``numpy.savez_compressed`` would eat as its own parameters.

    ``file`` is its positional argument. ``allow_pickle`` is keyword-only from
    NumPy 2 on, where an array of that name is swallowed as the flag and the
    archive comes out empty; under NumPy 1.15.2, 1.24.4 and 1.26.4 it survives.
    The helper refuses it in every environment, so a converter written under
    NumPy 1 cannot become lossy when someone reruns it under NumPy 2.
    """
    for name in archive.RESERVED_ARRAY_NAMES:
        with _Workspace() as workspace:
            error = _expect(ValueError, _write, workspace, arrays={name: np.zeros(3)})
            assert "collides" in str(error), (name, error)


def test_empty_archive_is_refused() -> None:
    """An archive with no arrays records nothing and should not exist."""
    with _Workspace() as workspace:
        _expect(ValueError, _write, workspace, arrays={})


def test_missing_upstream_field_is_refused() -> None:
    """Every ``upstream`` key is required, even when its value is empty."""
    with _Workspace() as workspace:
        upstream = dict(METADATA["upstream"])
        del upstream["license_file"]
        error = _expect(ValueError, _write, workspace, upstream=upstream)
        assert "license_file" in str(error), error


def test_converter_cannot_override_measured_versions() -> None:
    """``python`` and ``numpy`` are read from the interpreter, not supplied."""
    with _Workspace() as workspace:
        error = _expect(ValueError, _write, workspace, converter={"numpy": "0.0.0"})
        assert "numpy" in str(error), error


def test_sources_are_required() -> None:
    """An archive whose origin is unrecorded cannot be audited."""
    with _Workspace() as workspace:
        error = _expect(ValueError, _write, workspace, sources=[])
        assert "sources" in str(error), error


def test_archive_must_be_npz() -> None:
    """The extension is part of the contract with the reader."""
    with _Workspace() as workspace:
        destination = os.path.join(workspace, "fixture.pkl")
        source = os.path.join(workspace, "source.bin")
        with open(source, "wb") as handle:
            handle.write(b"x")
        kwargs = dict(METADATA)
        kwargs.update({"sources": [source]})
        error = _expect(
            ValueError, archive.write_archive, destination, ARRAYS, **kwargs
        )
        assert ".npz" in str(error), error


def test_missing_source_is_refused() -> None:
    """A source path that does not exist cannot be hashed."""
    with _Workspace() as workspace:
        _expect(IOError, _write, workspace, sources=[os.path.join(workspace, "gone")])


# --------------------------------------------------------------------------
# The provenance record
# --------------------------------------------------------------------------


def test_provenance_has_exactly_the_documented_fields() -> None:
    """The field set is CRISPRme2's, and nothing has drifted into it."""
    with _Workspace() as workspace:
        _, _, record = _write(workspace)
        assert sorted(record) == sorted(
            [
                "model",
                "paper",
                "doi",
                "upstream",
                "sources",
                "converter",
                "archive",
                "agreement",
            ]
        ), sorted(record)
        assert sorted(record["upstream"]) == sorted(archive.REQUIRED_UPSTREAM)
        assert sorted(record["archive"]) == sorted(
            ["file", "format_version", "bytes", "sha256"]
        )
        assert record["agreement"] is None


def test_converter_records_the_running_environment() -> None:
    """The versions recorded are this interpreter's, not the caller's claim."""
    with _Workspace() as workspace:
        _, _, record = _write(workspace, converter={"h5py": "3.7.0"})
        assert record["converter"]["python"] == sys.version.split()[0]
        assert record["converter"]["numpy"] == np.__version__
        assert record["converter"]["h5py"] == "3.7.0"


def test_sources_are_hashed_and_relative() -> None:
    """Each source carries its digest, and no machine's layout leaks in."""
    with _Workspace() as workspace:
        _, _, record = _write(workspace)
        assert len(record["sources"]) == 1
        entry = record["sources"][0]
        assert entry["path"] == "source.bin", entry
        assert len(entry["sha256"]) == 64, entry


def test_provenance_sits_beside_the_archive() -> None:
    """``fixture.npz`` is described by ``fixture_provenance.json``."""
    with _Workspace() as workspace:
        destination, provenance, _ = _write(workspace)
        assert provenance == archive.provenance_path(destination)
        assert os.path.basename(provenance) == "fixture_provenance.json"


# --------------------------------------------------------------------------
# Recording agreement later, from the target environment
# --------------------------------------------------------------------------


def test_record_agreement_changes_nothing_else() -> None:
    """Only the ``agreement`` block moves."""
    with _Workspace() as workspace:
        _, provenance, before = _write(workspace)
        archive.record_agreement(provenance, AGREEMENT)
        with open(provenance) as handle:
            after = json.load(handle)
        assert after["agreement"] == AGREEMENT
        untouched_before = copy.deepcopy(before)
        untouched_after = copy.deepcopy(after)
        del untouched_before["agreement"], untouched_after["agreement"]
        assert untouched_before == untouched_after


def test_record_agreement_requires_every_field() -> None:
    """A partial agreement is worse than none, because it reads as complete."""
    with _Workspace() as workspace:
        _, provenance, _ = _write(workspace)
        partial = dict(AGREEMENT)
        del partial["max_abs"]
        error = _expect(ValueError, archive.record_agreement, provenance, partial)
        assert "max_abs" in str(error), error


def test_record_agreement_refuses_a_stale_archive() -> None:
    """A parity figure must not be attached to a rebuilt archive."""
    with _Workspace() as workspace:
        destination, provenance, _ = _write(workspace)
        with open(destination, "ab") as handle:
            handle.write(b"\x00")
        error = _expect(ValueError, archive.record_agreement, provenance, AGREEMENT)
        assert "no longer matches" in str(error), error


def test_record_agreement_needs_the_archive_present() -> None:
    """The provenance alone proves nothing."""
    with _Workspace() as workspace:
        destination, provenance, _ = _write(workspace)
        os.remove(destination)
        _expect(IOError, archive.record_agreement, provenance, AGREEMENT)


def test_record_agreement_can_be_repeated() -> None:
    """Re-measuring and re-recording is allowed; the last figure wins."""
    with _Workspace() as workspace:
        _, provenance, _ = _write(workspace)
        archive.record_agreement(provenance, AGREEMENT)
        revised = dict(AGREEMENT)
        revised["exact"] = 327
        archive.record_agreement(provenance, revised)
        with open(provenance) as handle:
            assert json.load(handle)["agreement"]["exact"] == 327


def main() -> int:
    """Run every test in this module and report.

    Returns
    -------
    int
        0 if all passed, 1 otherwise.
    """
    names = sorted(name for name in globals() if name.startswith("test_"))
    failures = []
    for name in names:
        try:
            globals()[name]()
        except Exception:
            failures.append(name)
            print("FAIL {}".format(name))
            traceback.print_exc(file=sys.stdout)
        else:
            print("ok   {}".format(name))
    print("")
    print(
        "{}/{} passed under python {} / numpy {}".format(
            len(names) - len(failures),
            len(names),
            sys.version.split()[0],
            np.__version__,
        )
    )
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
