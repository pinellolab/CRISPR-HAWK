"""Tests for the parity comparison helper itself.

Issue #13, action 13.9. These test ``parity.py``'s own logic against tables
built here, not the committed vectors against the current code - that is action
13.11's job. So they need neither the models nor the captures and run anywhere.

They exist because a comparison helper that silently reports agreement is
indistinguishable from one that works, and every later check in this issue is
built on top of it. Each mismatch class the module counts has a test that
produces exactly that class and nothing else.
"""

import pytest

from tests import parity
from tests.reference import vectors

#: Two columns and three rows is enough for every case here: one row that
#: agrees, one that is perturbed, one spare.
COLUMNS = ("alpha", "beta")
KEYS = ("row0", "row1", "row2")


def table(**overrides):
    """Build a small table, optionally changing one cell.

    Parameters
    ----------
    **overrides
        ``<key>_<column>=value`` replaces that cell, e.g. ``row1_alpha=1.5``.

    Returns
    -------
    dict
        ``{ref_id: {column: cell}}``.
    """
    built = {
        "row0": {"alpha": 1.0, "beta": float("nan")},
        "row1": {"alpha": 2.5, "beta": "!CrisprHawkRs3ScoreError"},
        "row2": {"alpha": -0.75, "beta": 100.0},
    }
    for name, value in overrides.items():
        key, column = name.split("_", 1)
        built[key][column] = value
    return built


def compare(**overrides):
    """Compare the base table against a copy with *overrides* applied.

    Parameters
    ----------
    **overrides
        As :func:`table`.

    Returns
    -------
    ParityResult
        The comparison.
    """
    return parity.compare_cells(COLUMNS, table(), table(**overrides))


def column(result, name):
    """Pull one column's report out of a result.

    Parameters
    ----------
    result : ParityResult
        The comparison.
    name : str
        Column name.

    Returns
    -------
    ColumnReport
        That column.
    """
    return next(report for report in result.columns if report.name == name)


def test_identical_tables_agree_exactly():
    """A table compared with itself reports every cell exact and nothing wrong."""
    result = compare()
    assert result.structural == 0
    assert result.max_abs == 0.0 and result.max_rel == 0.0
    for name in COLUMNS:
        report = column(result, name)
        assert report.rows == len(KEYS)
        assert report.agree == len(KEYS)
        assert report.exact == len(KEYS)


def test_nan_agrees_with_nan_and_a_refusal_with_the_same_refusal():
    """The two cells that are not numbers still compare equal to themselves."""
    report = column(compare(), "beta")
    assert report.agree == 3
    assert report.mismatches == 0


def test_a_refusal_agrees_across_both_spellings():
    """A capture writes a bare class name; a file reads it back prefixed."""
    bare = table(row1_beta="CrisprHawkRs3ScoreError")
    result = parity.compare_cells(COLUMNS, table(), bare)
    assert column(result, "beta").mismatches == 0
    assert result.structural == 0


def test_a_numeric_delta_is_measured_and_located():
    """The absolute and relative maxima, and the row they occur at."""
    report = column(compare(row1_alpha=2.5 + 1e-9), "alpha")
    assert report.mismatches == 0
    assert report.agree == 2
    assert report.max_abs == pytest.approx(1e-9, rel=1e-6)
    assert report.max_rel == pytest.approx(1e-9 / 2.5, rel=1e-6)
    assert report.max_abs_key == "row1"
    assert report.max_rel_key == "row1"


def test_signed_zero_agrees_but_is_not_exact():
    """-0.0 equals 0.0, so it is no divergence; the bit check still sees it.

    This is the distinction between ``agree`` and ``exact``. A port that emitted
    -0.0 where the reference holds 0.0 has changed nothing numerically, and a
    max-divergence number can never show it.
    """
    base = parity.compare_cells(
        COLUMNS, table(row2_beta=0.0), table(row2_beta=-0.0)
    )
    report = column(base, "beta")
    assert report.agree == 3
    assert report.exact == 2
    assert report.max_abs == 0.0
    assert base.structural == 0


@pytest.mark.parametrize(
    "overrides,expected_class",
    [
        ({"row0_beta": 0.5}, "nan_expected_value_given"),
        ({"row2_beta": float("nan")}, "value_expected_nan_given"),
        ({"row1_beta": 0.5}, "raise_expected_value_given"),
        ({"row2_beta": "!CrisprHawkAzimuthScoreError"}, "value_expected_raise_given"),
        ({"row1_beta": "!SomethingElseError"}, "different_raise"),
    ],
)
def test_each_mismatch_class_is_counted_alone(overrides, expected_class):
    """Every class is produced by exactly one kind of change, and no other."""
    result = compare(**overrides)
    report = column(result, "beta")
    assert getattr(report, expected_class) == 1
    assert report.mismatches == 1
    assert result.structural == 1
    others = (
        "nan_expected_value_given",
        "value_expected_nan_given",
        "raise_expected_value_given",
        "value_expected_raise_given",
        "different_raise",
    )
    for name in others:
        if name != expected_class:
            assert getattr(report, name) == 0, name


def test_a_mismatch_is_not_also_a_divergence():
    """Classed cells stay out of the maxima, which describe numbers only."""
    report = column(compare(row0_beta=1e6), "beta")
    assert report.nan_expected_value_given == 1
    assert report.max_abs == 0.0
    assert report.max_rel == 0.0


def test_missing_and_extra_rows_are_reported():
    """A candidate that drops or adds a row is structurally different."""
    short = table()
    del short["row1"]
    result = parity.compare_cells(COLUMNS, table(), short)
    assert result.missing_rows == ["row1"]
    assert result.extra_rows == []
    assert column(result, "alpha").rows == 2
    assert result.structural == 1

    long = table()
    long["row3"] = {"alpha": 0.0, "beta": 0.0}
    result = parity.compare_cells(COLUMNS, table(), long)
    assert result.extra_rows == ["row3"]
    assert result.structural == 1


def test_missing_and_extra_columns_are_reported():
    """A candidate that drops a column does not silently compare the rest."""
    thin = {key: {"alpha": row["alpha"]} for key, row in table().items()}
    result = parity.compare_cells(COLUMNS, table(), thin)
    assert result.missing_columns == ["beta"]
    assert [report.name for report in result.columns] == ["alpha"]
    assert result.structural == 1

    wide = {key: dict(row, gamma=1.0) for key, row in table().items()}
    result = parity.compare_cells(COLUMNS, table(), wide)
    assert result.extra_columns == ["gamma"]
    assert result.structural == 1


def test_relative_divergence_is_symmetric_and_defined_at_zero():
    """|a-b| / max(|a|,|b|) needs no reference-is-denominator convention."""
    forward = parity.compare_cells(
        ("alpha",), {"k": {"alpha": 1.0}}, {"k": {"alpha": 2.0}}
    )
    backward = parity.compare_cells(
        ("alpha",), {"k": {"alpha": 2.0}}, {"k": {"alpha": 1.0}}
    )
    assert column(forward, "alpha").max_rel == column(backward, "alpha").max_rel
    both_zero = parity.compare_cells(
        ("alpha",), {"k": {"alpha": 0.0}}, {"k": {"alpha": 0.0}}
    )
    assert column(both_zero, "alpha").max_rel == 0.0


def test_a_repeated_key_is_refused(tmp_path):
    """Two rows with one key would make the comparison quietly partial."""
    path = tmp_path / "doubled.tsv"
    rows = [
        {vectors.KEY_COLUMN: "same", "alpha": 1.0},
        {vectors.KEY_COLUMN: "same", "alpha": 2.0},
    ]
    provenance = vectors.build_provenance(["alpha"], len(rows), str(tmp_path))
    vectors.write_scores(str(path), ["alpha"], rows, provenance)
    with pytest.raises(ValueError, match="appears twice"):
        parity.compare_scores(str(path), str(path))


def test_scores_compare_through_files(tmp_path):
    """The file path and the in-memory path agree on the same perturbation."""
    rows = [
        {vectors.KEY_COLUMN: key, "alpha": value}
        for key, value in (("row0", 1.0), ("row1", 2.5), ("row2", -0.75))
    ]
    reference = tmp_path / "reference.tsv"
    candidate = tmp_path / "candidate.tsv"
    provenance = vectors.build_provenance(["alpha"], len(rows), str(tmp_path))
    vectors.write_scores(str(reference), ["alpha"], rows, provenance)
    vectors.write_scores(
        str(candidate),
        ["alpha"],
        parity.perturb(rows, "alpha", "row1", 2e-9),
        provenance,
    )
    report = column(parity.compare(str(reference), str(candidate)), "alpha")
    assert report.max_abs == pytest.approx(2e-9, rel=1e-6)
    assert report.max_abs_key == "row1"
    assert report.mismatches == 0


def test_features_compare_by_name_not_by_position(tmp_path):
    """Right numbers in the wrong column order is a structural difference."""
    numpy = pytest.importorskip("numpy")
    matrix = numpy.array([[1.0, 2.0], [3.0, 4.0]])
    reference = tmp_path / "reference.npz"
    candidate = tmp_path / "candidate.npz"
    provenance = vectors.build_provenance(["f"], matrix.shape[0], str(tmp_path))
    vectors.write_features(str(reference), matrix, ["one", "two"], provenance)
    vectors.write_features(
        str(candidate), matrix[:, ::-1], ["two", "one"], provenance
    )
    # Swapping both the columns and their names is the same matrix, so this
    # agrees; comparing by position would have called it a divergence.
    result = parity.compare(str(reference), str(candidate))
    assert result.structural == 0
    assert result.max_abs == 0.0

    # Reversing the columns but keeping the names is the failure these files
    # exist to catch: every cell moves by 1.0 and nothing looks structurally off.
    vectors.write_features(str(candidate), matrix[:, ::-1], ["one", "two"], provenance)
    result = parity.compare(str(reference), str(candidate))
    assert result.max_abs == 1.0
    assert result.structural == 0


def test_features_reject_a_row_count_mismatch(tmp_path):
    """Positional row comparison is meaningless across different heights."""
    numpy = pytest.importorskip("numpy")
    reference = tmp_path / "reference.npz"
    candidate = tmp_path / "candidate.npz"
    tall = numpy.array([[1.0], [2.0], [3.0]])
    short = numpy.array([[1.0], [2.0]])
    vectors.write_features(
        str(reference),
        tall,
        ["f"],
        vectors.build_provenance(["f"], tall.shape[0], str(tmp_path)),
    )
    vectors.write_features(
        str(candidate),
        short,
        ["f"],
        vectors.build_provenance(["f"], short.shape[0], str(tmp_path)),
    )
    with pytest.raises(ValueError, match="candidate rows"):
        parity.compare(str(reference), str(candidate))


def test_perturb_refuses_an_unknown_key():
    """A typo in a test's key must not silently perturb nothing."""
    rows = [{vectors.KEY_COLUMN: "row0", "alpha": 1.0}]
    with pytest.raises(KeyError):
        parity.perturb(rows, "alpha", "nope", 1.0)


def test_main_fails_only_on_structural_difference(tmp_path, capsys):
    """Numeric divergence alone is reported, not failed: the port sets the bar."""
    rows = [{vectors.KEY_COLUMN: "row0", "alpha": 1.0}]
    reference = tmp_path / "reference.tsv"
    candidate = tmp_path / "candidate.tsv"
    provenance = vectors.build_provenance(["alpha"], len(rows), str(tmp_path))
    vectors.write_scores(str(reference), ["alpha"], rows, provenance)

    vectors.write_scores(
        str(candidate),
        ["alpha"],
        parity.perturb(rows, "alpha", "row0", 0.25),
        provenance,
    )
    assert parity.main([str(reference), str(candidate)]) == 0
    assert "max_abs 2.500e-01" in capsys.readouterr().out

    vectors.write_scores(
        str(candidate),
        ["alpha"],
        [{vectors.KEY_COLUMN: "row0", "alpha": "!SomeError"}],
        provenance,
    )
    assert parity.main([str(reference), str(candidate)]) == 1


def test_main_reports_a_missing_file(tmp_path, capsys):
    """A path typo exits 2 rather than comparing nothing and passing."""
    assert parity.main([str(tmp_path / "absent.tsv"), str(tmp_path / "gone.tsv")]) == 2
    assert "no such file" in capsys.readouterr().err
