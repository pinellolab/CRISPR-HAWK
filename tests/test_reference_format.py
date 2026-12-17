"""Round-trip tests for the reference vector file format.

Issue #13, action 13.4. These need neither the models nor the network, so they
run in CI, and they are the guard that stops a format bug from silently making
every captured vector lossy.
"""

import json
import math
import os
import struct

import numpy as np
import pytest

from tests.reference import vectors

#: Values a score vector has to survive exactly. The subnormal and the signed
#: zeros are the cases a naive '%.17g' or a round() would quietly damage.
EXACT_VALUES = (
    0.0,
    -0.0,
    1.0,
    -1.0,
    0.1,
    1 / 3,
    5e-324,  # smallest positive subnormal
    2.2250738585072014e-308,  # smallest normal
    1.7976931348623157e308,  # largest finite
    -0.9960000000000001,
    47.265432109876543,
    1e-17,
)


def bits(value: float) -> bytes:
    """Return the IEEE-754 bytes of *value*, so -0.0 and 0.0 are distinguishable."""
    return struct.pack("<d", value)


def test_repr_round_trips_every_exact_value():
    """Every finite value survives encode/decode bit for bit, signs included."""
    for value in EXACT_VALUES:
        decoded = vectors.decode_cell(vectors.encode_cell(value))
        assert bits(decoded) == bits(value), value


def test_nan_and_infinities_round_trip():
    """NaN and both infinities survive, and NaN is recognisable as NaN."""
    assert math.isnan(vectors.decode_cell(vectors.encode_cell(float("nan"))))
    assert vectors.decode_cell(vectors.encode_cell(float("inf"))) == float("inf")
    assert vectors.decode_cell(vectors.encode_cell(float("-inf"))) == float("-inf")


def test_exception_cells_round_trip_and_stay_distinguishable():
    """A refusal round-trips, keeps its prefix, and never decodes to a number."""
    encoded = vectors.encode_cell("CrisprHawkRs3ScoreError")
    assert encoded == "!CrisprHawkRs3ScoreError"
    decoded = vectors.decode_cell(encoded)
    assert isinstance(decoded, str) and decoded == encoded
    # idempotent: encoding an already-prefixed name does not double the prefix
    assert vectors.encode_cell(encoded) == encoded


def test_empty_exception_name_is_refused():
    """A bare prefix carries no information and is rejected."""
    with pytest.raises(ValueError):
        vectors.encode_cell("!")


def test_same_cell_treats_nan_as_agreeing_with_nan():
    """Two vectors that both say out-of-domain agree; a number there does not."""
    nan = float("nan")
    assert vectors.same_cell(nan, nan)
    assert not vectors.same_cell(nan, 0.0)
    assert not vectors.same_cell(0.0, nan)
    assert vectors.same_cell("!E", "!E")
    assert not vectors.same_cell("!E", "!F")
    assert not vectors.same_cell("!E", 1.0)
    # a capture writes the bare class name, a file reads it back prefixed
    assert vectors.same_cell("E", "!E")
    assert vectors.raised_name("!E") == "E" == vectors.raised_name("E")
    assert vectors.raised_name(1.0) is None
    assert vectors.same_cell(0.0, -0.0)  # IEEE equality, as a comparison should


def provenance_for(rows, scores=("azimuth", "rs3")):
    """Build a provenance block for a test file of *rows* rows."""
    return vectors.build_provenance(list(scores), rows, repo=os.getcwd())


def test_scores_file_round_trips(tmp_path):
    """A written score file reads back with identical cells and provenance."""
    scores = ["azimuth", "rs3", "cfdon"]
    rows = [
        {"ref_id": "aaaa0001", "azimuth": 0.4353, "rs3": -1.5924, "cfdon": 1.0},
        {
            "ref_id": "aaaa0002",
            "azimuth": 0.0,
            "rs3": float("nan"),
            "cfdon": float("nan"),
        },
        {
            "ref_id": "aaaa0003",
            "azimuth": -0.0,
            "rs3": "CrisprHawkRs3ScoreError",
            "cfdon": 5e-324,
        },
    ]
    path = str(tmp_path / "scores.tsv")
    vectors.write_scores(path, scores, rows, provenance_for(len(rows), scores))
    names, back, provenance = vectors.read_scores(path)
    assert names == scores
    assert [r["ref_id"] for r in back] == [r["ref_id"] for r in rows]
    for original, restored in zip(rows, back):
        for score in scores:
            assert vectors.same_cell(original[score], restored[score]), score
    # -0.0 must not have become 0.0
    assert bits(back[2]["azimuth"]) == bits(-0.0)
    assert provenance["rows"] == len(rows)
    assert provenance["scores"] == scores


def test_write_rejects_a_provenance_that_miscounts(tmp_path):
    """The row count is an invariant, not a comment."""
    rows = [{"ref_id": "a", "azimuth": 1.0, "rs3": 2.0}]
    bad = provenance_for(99)
    with pytest.raises(ValueError, match="99 rows"):
        vectors.write_scores(str(tmp_path / "x.tsv"), ["azimuth", "rs3"], rows, bad)


def test_write_rejects_a_row_missing_a_score(tmp_path):
    """A hole in a row is a bug, not an implicit NaN."""
    rows = [{"ref_id": "a", "azimuth": 1.0}]
    with pytest.raises(ValueError, match="has no"):
        vectors.write_scores(
            str(tmp_path / "x.tsv"), ["azimuth", "rs3"], rows, provenance_for(1)
        )


def test_truncated_file_is_detected(tmp_path):
    """A file cut short reads as an error, not as a shorter vector."""
    scores = ["azimuth"]
    rows = [{"ref_id": f"r{i}", "azimuth": float(i)} for i in range(10)]
    path = tmp_path / "scores.tsv"
    vectors.write_scores(str(path), scores, rows, provenance_for(len(rows), scores))
    kept = path.read_text().split("\n")
    path.write_text("\n".join(kept[:-4]) + "\n")
    with pytest.raises(ValueError, match="truncated"):
        vectors.read_scores(str(path))


def test_write_is_atomic(tmp_path):
    """A write that fails leaves the previous file, and no .partial behind."""
    scores = ["azimuth"]
    path = str(tmp_path / "scores.tsv")
    good = [{"ref_id": "a", "azimuth": 1.0}]
    vectors.write_scores(path, scores, good, provenance_for(1, scores))
    with pytest.raises(ValueError):
        vectors.write_scores(path, scores, [{"ref_id": "b"}], provenance_for(1, scores))
    _, back, _ = vectors.read_scores(path)
    assert [r["ref_id"] for r in back] == ["a"]
    assert not [p for p in os.listdir(str(tmp_path)) if p.endswith(".partial")]


def test_features_round_trip(tmp_path):
    """A feature matrix and its column names survive exactly."""
    rng = np.random.default_rng(0)
    matrix = rng.standard_normal((7, 5))
    matrix[0, 0] = -0.0
    matrix[0, 1] = 5e-324
    names = ["GC", "A_1", "C_1", "T_1", "G_1"]  # sglearn's ACTG order, not ACGT
    path = str(tmp_path / "features.npz")
    vectors.write_features(path, matrix, names, provenance_for(7))
    back, back_names, provenance = vectors.read_features(path)
    assert back_names == names
    assert back.dtype == np.float64
    assert np.array_equal(back, matrix)
    assert bits(float(back[0, 0])) == bits(-0.0)
    assert provenance["rows"] == 7


def test_features_are_read_without_pickle_and_are_read_only(tmp_path):
    """The archive loads under allow_pickle=False and cannot be mutated in place."""
    matrix = np.arange(12, dtype=np.float64).reshape(3, 4)
    path = str(tmp_path / "features.npz")
    vectors.write_features(path, matrix, list("abcd"), provenance_for(3))
    with np.load(path, allow_pickle=False) as archive:
        assert "features" in archive
    back, _, _ = vectors.read_features(path)
    with pytest.raises(ValueError):
        back[0, 0] = 1.0


def test_features_reject_a_name_count_mismatch(tmp_path):
    """A matrix whose names do not describe it is refused at write time."""
    matrix = np.zeros((2, 3))
    with pytest.raises(ValueError, match="names"):
        vectors.write_features(
            str(tmp_path / "f.npz"), matrix, ["a", "b"], provenance_for(2)
        )


def test_provenance_records_what_the_criterion_asks_for():
    """Every field issue #13's provenance criterion names is present."""
    provenance = vectors.build_provenance(["rs3"], 3, repo=os.getcwd())
    for field in (
        "environment",
        "python",
        "platform",
        "packages",
        "inputs",
        "commit",
        "rows",
        "captured",
        "score_environments",
    ):
        assert field in provenance, field
    # rs3's inference path, read at runtime rather than from a conda query
    assert set(provenance["packages"]) == set(vectors.SCORE_PACKAGES["rs3"])
    assert json.dumps(provenance)  # must stay serialisable
